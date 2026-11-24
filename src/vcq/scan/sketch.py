"""Who is in the cohort: pedigree structure and sex.

With a PED file, founders and trios come from the pedigree. Without one,
every sample is treated as unrelated. On real human data a supplied pedigree
is validated with peddy (:func:`peddy_check`), and relationships the
genotypes contradict are dropped (:func:`apply_check`) before the scan, so
pedigree-based estimators never see them (docs/decisions/0003-peddy.md).
"""

from __future__ import annotations

import os
import tempfile
import warnings
from dataclasses import dataclass, replace

import numpy as np

from vcq.config import GenomeConfig

MALE, FEMALE, UNKNOWN_SEX = 1, 2, 0


@dataclass(frozen=True)
class Pedigree:
    """Cohort structure, expressed as indexes into the VCF sample order.

    Attributes
    ----------
    samples
        Sample names in VCF order.
    founders
        Boolean mask: samples with no parent in the cohort. Frequency-based
        statistics use founders only, because relatives share rare variants.
    trios
        ``int`` array of shape ``(n_trios, 3)``: child, father, mother indexes.
    sex
        ``int8`` array: 1 male, 2 female, 0 unknown (to be inferred).
    spectrum
        Boolean mask of the samples the carrier spectrum is counted over
        (:func:`spectrum_set`), or ``None`` for the founders. Only
        ``Counters.carrier_hist`` uses it (docs/decisions/0012).
    strata
        Extra carrier-spectrum strata: name (an ancestry label, or
        ``"covered"``) to a boolean sample mask, intersected with the
        spectrum set when counting. ``None`` for the whole set only.
    relatives
        Close-relative pairs whose rare-variant sharing is counted:
        ``(index_a, index_b, relationship)`` (:func:`relative_pairs`).
    """

    samples: tuple[str, ...]
    founders: np.ndarray
    trios: np.ndarray
    sex: np.ndarray
    spectrum: np.ndarray | None = None
    strata: dict[str, np.ndarray] | None = None
    relatives: tuple[tuple[int, int, str], ...] = ()

    @property
    def n_founders(self) -> int:
        return int(self.founders.sum())

    @property
    def spectrum_mask(self) -> np.ndarray:
        """The spectrum set: :attr:`spectrum`, or the founders when it is unset."""
        return self.founders if self.spectrum is None else self.spectrum

    @property
    def n_spectrum(self) -> int:
        return int(self.spectrum_mask.sum())

    @classmethod
    def unrelated(cls, samples: list[str]) -> "Pedigree":
        """A cohort with no pedigree: everyone is a founder, sex unknown."""
        n = len(samples)
        return cls(
            samples=tuple(samples),
            founders=np.ones(n, dtype=bool),
            trios=np.zeros((0, 3), dtype=np.int64),
            sex=np.zeros(n, dtype=np.int8),
        )

    @classmethod
    def from_ped(cls, path: str, samples: list[str]) -> "Pedigree":
        """Read a six-column PED file and align it to the VCF sample order.

        Samples in the VCF but absent from the PED are treated as founders of
        unknown sex. A trio is recorded only when the child and both parents
        are in the VCF.
        """
        index = {s: i for i, s in enumerate(samples)}
        n = len(samples)
        founders = np.ones(n, dtype=bool)
        sex = np.zeros(n, dtype=np.int8)
        trios: list[tuple[int, int, int]] = []
        with open(path) as handle:
            for line in handle:
                if not line.strip() or line.startswith("#"):
                    continue
                _fam, sid, father, mother, sx, *_ = line.split()
                if sid not in index:
                    continue
                i = index[sid]
                sex[i] = int(sx) if sx in ("1", "2") else UNKNOWN_SEX
                if father in index or mother in index:
                    founders[i] = False
                if father in index and mother in index:
                    trios.append((i, index[father], index[mother]))
        return cls(
            samples=tuple(samples),
            founders=founders,
            trios=np.array(trios, dtype=np.int64).reshape(-1, 3),
            sex=sex,
        )


def infer_sex(x_het: np.ndarray, x_homalt: np.ndarray, known: np.ndarray) -> np.ndarray:
    """Fill in unknown sex from heterozygosity on the non-PAR X chromosome.

    Males are hemizygous, so almost all their X genotypes are homozygous.
    A sample whose het fraction on X is below 0.25 is called male. Samples
    with fewer than 20 X genotypes stay unknown.

    Parameters
    ----------
    x_het, x_homalt
        Per-sample counts of het and hom-alt genotypes on non-PAR X.
    known
        Sex from the pedigree (0 where unknown); known values are kept.
    """
    sex = known.copy()
    total = x_het + x_homalt
    ratio = np.divide(x_het, total, out=np.full(len(total), np.nan), where=total > 0)
    unknown = (sex == UNKNOWN_SEX) & (total >= 20)
    sex[unknown & (ratio < 0.25)] = MALE
    sex[unknown & (ratio >= 0.25)] = FEMALE
    return sex


# --------------------------------------------------------------------------
# Pedigree validation with peddy (docs/decisions/0003-peddy.md, 0007).
# --------------------------------------------------------------------------

#: Builds whose coordinates match the site lists peddy ships. Anything else
#: (the simulated build, non-human species) skips the check.
PEDDY_SITES = {"GRCh38": "GRCH38.sites", "GRCh37": "GRCH37.sites", "b37": "GRCH37.sites"}

#: Largest gap between observed and pedigree-expected relatedness that is
#: still consistent. 0.17 is peddy's own threshold for flagging a pair; it is
#: about half the step between first- and second-degree relatives (0.5, 0.25).
REL_TOLERANCE = 0.17

#: Fewest shared informative sites for peddy's relatedness on a pair to be
#: judged. peddy samples ~24,000 sites genome-wide. A single chromosome
#: gives a few hundred linked sites: on 1000 Genomes chr22 (577 sites) the
#: relatedness of unrelated pairs spread from about -0.5 to +0.4, so a pair
#: is judged only with genome-wide data (the same bar as ancestry).
MIN_PEDDY_SITES = 5000

#: Relatedness above which two samples are the same person.
DUPLICATE_REL = 0.85
#: Relatedness above which a pair is first-degree (parent-child or siblings).
FIRST_DEGREE_REL = 0.35
#: Largest share of sites with opposite homozygotes (IBS0) for a first-degree
#: pair to be parent-child. A parent and child share an allele at every
#: site, so IBS0 is zero apart from genotyping error; full siblings share no
#: allele identical by descent at a quarter of sites, so their IBS0 rate is
#: about a quarter of an unrelated pair's (~0.6-0.8% at peddy's sites). peddy's
#: own ``predicted_parents`` called a simulated sibling pair with 0.6% IBS0
#: parent-child, so vcq classifies pairs itself with half that rate.
PARENT_IBS0 = 0.003

_SEX_CODES = {"male": MALE, "1": MALE, "female": FEMALE, "2": FEMALE}
_SEX_NAMES = {MALE: "male", FEMALE: "female", UNKNOWN_SEX: "unknown"}


@dataclass(frozen=True)
class PedigreeCheck:
    """Outcome of validating the pedigree against the genotypes.

    Attributes
    ----------
    status
        ``"ok"`` when peddy ran, ``"skipped"`` otherwise (see ``reason``).
    reason
        Why the check was skipped; empty when it ran.
    pairs
        Judged sample pairs (see :func:`judge_pairs`). Only pairs the
        pedigree relates, or that contradict it, are kept, so the record
        stays small for large cohorts.
    sex
        Judged sex-check rows (see :func:`judge_sex`), one per sample.
    n_pairs
        Pairs peddy reported, before trimming to ``pairs``.
    notes
        Non-fatal problems, for example a sex check that found no X sites.
    """

    status: str
    reason: str = ""
    pairs: tuple[dict, ...] = ()
    sex: tuple[dict, ...] = ()
    n_pairs: int = 0
    notes: tuple[str, ...] = ()

    @classmethod
    def skipped(cls, reason: str) -> "PedigreeCheck":
        return cls(status="skipped", reason=reason)

    @property
    def contradicted_pairs(self) -> dict[frozenset[str], str]:
        """Unordered sample pairs whose relatedness contradicts the pedigree, with reasons."""
        return {frozenset((p["sample_a"], p["sample_b"])): p["reason"] for p in self.pairs if p["contradicts"]}

    @property
    def sex_errors(self) -> set[str]:
        """Samples whose pedigree sex disagrees with the sex peddy infers."""
        return {r["sample"] for r in self.sex if r["contradicts"]}

    def to_dict(self) -> dict:
        return {
            "status": self.status,
            "reason": self.reason,
            "n_pairs": self.n_pairs,
            "n_contradicted_pairs": len(self.contradicted_pairs),
            "n_sex_errors": len(self.sex_errors),
            "pairs": list(self.pairs),
            "sex": list(self.sex),
            "notes": list(self.notes),
        }


def _records(frame) -> list[dict]:
    """Rows of a pandas DataFrame (what peddy returns) or a list of dicts."""
    if frame is None:
        return []
    if hasattr(frame, "to_dict"):
        return frame.to_dict("records")
    return list(frame)


def relationship(rel: float, ibs0: int, n: int) -> str:
    """Name a pair's relationship from relatedness and IBS0 (see the thresholds above).

    Returns one of ``"duplicate"``, ``"parent-child"``, ``"siblings"``,
    ``"second-degree"``, ``"unrelated"``.
    """
    if rel > DUPLICATE_REL:
        return "duplicate"
    if rel > FIRST_DEGREE_REL:
        return "parent-child" if n and ibs0 / n < PARENT_IBS0 else "siblings"
    if rel > REL_TOLERANCE:
        return "second-degree"
    return "unrelated"


def judge_pairs(rows: list[dict], pedigree_supplied: bool = True) -> list[dict]:
    """Decide which sample pairs contradict the pedigree.

    A pair contradicts the pedigree when peddy saw at least
    :data:`MIN_PEDDY_SITES` sites for it and any of these holds:

    * ``parent_error``: the pedigree calls them parent and child but IBS0 is
      too high, or IBS0 says parent and child and the pedigree does not;
    * ``sample_duplication_error``: the two samples are the same individual;
    * observed relatedness differs from the pedigree's expectation by more
      than :data:`REL_TOLERANCE`.

    Parameters
    ----------
    rows
        peddy ``ped_check`` rows: ``sample_a``, ``sample_b``, ``rel``,
        ``ibs0``, ``ibs2``, ``n``, ``pedigree_relatedness``,
        ``pedigree_parents``, ``predicted_parents``, ``parent_error``,
        ``sample_duplication_error``, and optionally ``rel_difference``
        (pedigree minus observed relatedness).

    pedigree_supplied
        ``False`` when vcq built an all-unrelated PED because none was given;
        a related pair is then reported as an unexpected relative rather
        than as a pedigree contradiction.

    Returns
    -------
    list of dict
        One plain-Python row per input pair with those fields plus
        ``informative`` (enough sites to judge), ``contradicts``, and
        ``reason``.
    """
    out = []
    for row in rows:
        rel = float(row.get("rel", 0.0))
        expected = float(row.get("pedigree_relatedness", 0.0))
        diff = float(row.get("rel_difference", expected - rel))
        n = int(row.get("n", 0))
        pedigree_parents = bool(row.get("pedigree_parents", False))
        informative = n >= MIN_PEDDY_SITES
        ibs0 = int(row.get("ibs0", 0))
        kind = relationship(rel, ibs0, n)
        duplicate = kind == "duplicate" or bool(row.get("sample_duplication_error", False))
        reasons: list[str] = []
        if informative:
            if duplicate:
                reasons.append("duplicate samples")
            elif pedigree_parents and kind != "parent-child":
                reasons.append(f"parent-child in pedigree, but genotypes say {kind}")
            elif kind == "parent-child" and pedigree_supplied and not pedigree_parents:
                reasons.append("parent-child by genotypes, not in pedigree")
            # Only relatedness above expectation suggests undeclared kin;
            # below it, a pair the pedigree relates is contradicted. Strongly
            # negative values between unrelated people reflect different
            # ancestries, not a pedigree error.
            if not duplicate and (rel - expected > REL_TOLERANCE or (expected > 0 and expected - rel > REL_TOLERANCE)):
                reasons.append(
                    f"relatedness {rel:.2f}, pedigree expects {expected:.2f}"
                    if pedigree_supplied
                    else f"unexpected {kind} (relatedness {rel:.2f})"
                )
        out.append(
            {
                "sample_a": str(row["sample_a"]),
                "sample_b": str(row["sample_b"]),
                "rel": round(rel, 4),
                "pedigree_relatedness": round(expected, 4),
                "rel_difference": round(diff, 4),
                "ibs0": ibs0,
                "ibs2": int(row.get("ibs2", 0)),
                "n": n,
                "pedigree_parents": pedigree_parents,
                "predicted_parents": kind == "parent-child",
                "relationship": kind if informative else "not judged",
                "informative": informative,
                "contradicts": bool(reasons),
                "reason": "; ".join(reasons),
            }
        )
    return out


def judge_sex(rows: list[dict]) -> list[dict]:
    """Decide which samples' pedigree sex contradicts the genotypes.

    A contradiction needs both a known pedigree sex and a confident peddy
    prediction. peddy flags every sample of unknown pedigree sex as an error,
    which is not a contradiction.

    Parameters
    ----------
    rows
        peddy ``sex_check`` rows: ``sample_id``, ``ped_sex``,
        ``predicted_sex``, ``het_ratio`` (X het / hom, unitless).

    Returns
    -------
    list of dict
        ``sample``, ``ped_sex``, ``predicted_sex``, ``het_ratio``, and
        ``contradicts``.
    """
    out = []
    for row in rows:
        ped = _SEX_CODES.get(str(row.get("ped_sex", "")).lower(), UNKNOWN_SEX)
        predicted = _SEX_CODES.get(str(row.get("predicted_sex", "")).lower(), UNKNOWN_SEX)
        ratio = float(row.get("het_ratio", float("nan")))
        out.append(
            {
                "sample": str(row["sample_id"]),
                "ped_sex": _SEX_NAMES[ped],
                "predicted_sex": _SEX_NAMES[predicted],
                "het_ratio": round(ratio, 4) if np.isfinite(ratio) else None,
                "contradicts": ped != UNKNOWN_SEX and predicted != UNKNOWN_SEX and ped != predicted,
            }
        )
    return out


def _keep_pair(pair: dict) -> bool:
    return pair["contradicts"] or pair["pedigree_parents"] or pair["pedigree_relatedness"] > 0


def _quietly(func, *args, **kwargs):
    """Call peddy with cyvcf2's empty-region warning silenced, in its workers too.

    peddy queries every site on its list, so each contig the VCF declares but
    does not contain prints one warning per site. Its worker processes start
    fresh, so the filter goes through ``PYTHONWARNINGS`` as well.
    """
    key, rule = "PYTHONWARNINGS", "ignore:no intervals found"
    before = os.environ.get(key)
    os.environ[key] = f"{before},{rule}" if before else rule
    try:
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", message="no intervals found")
            return func(*args, **kwargs)
    finally:
        if before is None:
            os.environ.pop(key, None)
        else:
            os.environ[key] = before


def peddy_check(
    vcf_path: str,
    ped_path: str | None,
    genome: GenomeConfig,
    samples: list[str] | None = None,
    has_depth: bool = True,
) -> PedigreeCheck:
    """Check relatedness (and a supplied pedigree) against the genotypes with peddy.

    Runs peddy's relatedness check (``Ped.ped_check``) and sex check on the
    VCF and judges each pair and sample with :func:`judge_pairs` and
    :func:`judge_sex`. peddy reads the VCF itself through cyvcf2; vcq code
    does not (docs/decisions/0007-peddy-reads-the-vcf.md).

    Without a PED (``ped_path`` is ``None``) every sample is treated as
    unrelated, so any related pair or duplicate peddy finds is reported as an
    unexpected relationship (docs/decisions/0011). Nothing is excluded for
    it: no trios are listed, and founders stay founders.

    Never raises. Returns a skipped check when peddy is not installed, when
    the build has no peddy site list (the simulated build, non-human data),
    when too few of peddy's sites are in the VCF, or when peddy fails.

    Parameters
    ----------
    vcf_path, ped_path
        The VCF and the six-column PED file, or ``None`` for no pedigree.
    genome
        The build; selects peddy's site list and the X PAR for the sex check.
    samples
        Sample names, needed only when ``ped_path`` is ``None``.
    has_depth
        Whether the VCF has FORMAT/DP. peddy drops genotypes below a depth
        of 5; without DP every depth reads as missing, so the filter is off.
    """
    if genome.name not in PEDDY_SITES:
        return PedigreeCheck.skipped(f"peddy's site lists cover human GRCh37/GRCh38 only, not build {genome.name!r}")
    try:
        import peddy
    except ImportError:
        return PedigreeCheck.skipped("peddy is not installed (pip install peddy)")

    sites = os.path.join(os.path.dirname(peddy.__file__), PEDDY_SITES[genome.name])
    supplied = ped_path is not None
    min_depth = 5 if has_depth else 0
    try:
        with tempfile.TemporaryDirectory() as tmp:
            if not supplied:
                ped_path = os.path.join(tmp, "unrelated.ped")
                with open(ped_path, "w") as fh:
                    fh.writelines(f"{s}\t{s}\t0\t0\t0\t-9\n" for s in samples or [])
            ped = peddy.Ped(ped_path)
            rows = _records(_quietly(ped.ped_check, vcf_path, sites=sites, min_depth=min_depth))
        pairs = judge_pairs(rows, pedigree_supplied=supplied)
    except Exception as err:  # peddy has many failure modes on real input; none may stop a run
        return PedigreeCheck.skipped(f"peddy relatedness failed: {type(err).__name__}: {err}")
    if not any(p["informative"] for p in pairs):
        return PedigreeCheck.skipped(
            f"too few of peddy's sites in the VCF to judge relatedness (need {MIN_PEDDY_SITES} per pair)"
        )

    notes: list[str] = []
    # peddy retries with a "chr" prefix only for unprefixed names, so pass X bare.
    x = genome.x_chrom.removeprefix("chr")
    pars = tuple(f"{x}:{start}-{end}" for start, end in genome.par)
    try:
        sex = judge_sex(_records(_quietly(ped.sex_check, vcf_path, pars=pars))) if supplied else []
    except Exception as err:
        sex = []
        notes.append(f"peddy sex check failed: {type(err).__name__}: {err}")
    if supplied and not sex and not notes:
        notes.append("peddy sex check found no X-chromosome sites")
    return PedigreeCheck(
        status="ok",
        pairs=tuple(p for p in pairs if _keep_pair(p)),
        sex=tuple(sex),
        n_pairs=len(pairs),
        notes=tuple(notes),
    )


#: Relationships that keep a pair out of the carrier spectrum together
#: (docs/decisions/0012). Third-degree and more distant relatives are not
#: resolved at peddy's sites.
CLOSE_RELATIONSHIPS = ("duplicate", "parent-child", "siblings", "second-degree")


def spectrum_set(
    samples: tuple[str, ...] | list[str],
    pairs: tuple[dict, ...] | list[dict],
    missing: np.ndarray,
    eligible: np.ndarray,
) -> tuple[np.ndarray, list[dict]]:
    """Choose the samples the carrier spectrum is counted over.

    Starting from ``eligible`` (the founders), samples are removed until no
    two remaining samples are a judged pair in :data:`CLOSE_RELATIONSHIPS`.
    Each step removes the sample in the most such pairs among those left;
    ties go to the sample with more missing genotypes, then to the later
    sample in VCF order, so the result does not depend on pair order.
    Pruning among the eligible samples only means a related non-founder
    never costs a founder its place.

    Parameters
    ----------
    samples
        Sample names in VCF order, shape ``(n,)``.
    pairs
        Judged pairs (:func:`judge_pairs` rows): ``sample_a``, ``sample_b``,
        ``relationship``. Pairs naming a sample not in ``samples`` are ignored.
    missing
        Missing genotypes per sample (any consistent count), shape ``(n,)``.
    eligible
        Boolean mask of samples that may enter the spectrum, shape ``(n,)``.

    Returns
    -------
    mask, pruned
        ``mask``: the spectrum set, bool, shape ``(n,)``. ``pruned``: one row
        per removed sample, in removal order, with ``sample``, ``pairs`` (its
        close pairs still open when it was removed), ``relationships``, and
        ``missing``.
    """
    index = {name: i for i, name in enumerate(samples)}
    keep = np.asarray(eligible, dtype=bool).copy()
    edges: dict[int, dict[int, str]] = {}
    for p in pairs:
        a, b = index.get(p["sample_a"]), index.get(p["sample_b"])
        if a is None or b is None or a == b or p.get("relationship") not in CLOSE_RELATIONSHIPS:
            continue
        if keep[a] and keep[b]:
            edges.setdefault(a, {})[b] = p["relationship"]
            edges.setdefault(b, {})[a] = p["relationship"]
    pruned: list[dict] = []
    while edges:
        worst = max(edges, key=lambda i: (len(edges[i]), int(missing[i]), i))
        partners = edges.pop(worst)
        for j in partners:
            del edges[j][worst]
            if not edges[j]:
                del edges[j]
        keep[worst] = False
        pruned.append(
            {
                "sample": samples[worst],
                "pairs": len(partners),
                "relationships": sorted({f"{rel} of {samples[j]}" for j, rel in partners.items()}),
                "missing": int(missing[worst]),
            }
        )
    return keep, pruned


#: Identity-by-descent probabilities ``(k0, k1, k2)``: the chance that a
#: pair shares 0, 1 or 2 chromosomes by descent at a site.
IBD = {
    "duplicate": (0.0, 0.0, 1.0),
    "parent-child": (0.0, 1.0, 0.0),
    "siblings": (0.25, 0.5, 0.25),
    "second-degree": (0.5, 0.5, 0.0),
}

#: Nominal coefficient of relationship, ``k1 / 2 + k2``: the chance that a
#: relative carries an allele a heterozygous person carries, by descent.
RELATEDNESS = {kind: k1 / 2 + k2 for kind, (k0, k1, k2) in IBD.items()}


def relative_pairs(
    samples: tuple[str, ...] | list[str], judged: tuple[dict, ...] | list[dict], trios: np.ndarray
) -> list[dict]:
    """Close-relative pairs for the rare-variant sharing estimator.

    Pairs come from the relatedness check (relationships in
    :data:`CLOSE_RELATIONSHIPS`), and from the pedigree: each kept trio
    gives two parent-child pairs, and children who share both parents are
    siblings. A pair named by both keeps the relatedness check's name.

    Returns
    -------
    list of dict
        ``a``, ``b`` (sample indexes), ``sample_a``, ``sample_b``,
        ``relationship``, ``r`` (:data:`RELATEDNESS`), ``k0`` and ``k1``
        (:data:`IBD`), and ``source`` (``"relatedness"`` or ``"pedigree"``),
        in a stable order.
    """
    index = {name: i for i, name in enumerate(samples)}
    found: dict[frozenset, tuple[int, int, str, str]] = {}
    for p in judged:
        a, b, kind = index.get(p["sample_a"]), index.get(p["sample_b"]), p.get("relationship")
        if a is not None and b is not None and a != b and kind in RELATEDNESS:
            found[frozenset((a, b))] = (min(a, b), max(a, b), kind, "relatedness")
    parents: dict[tuple[int, int], list[int]] = {}
    for child, father, mother in np.asarray(trios).reshape(-1, 3).tolist():
        for parent in (father, mother):
            found.setdefault(
                frozenset((child, parent)), (min(child, parent), max(child, parent), "parent-child", "pedigree")
            )
        parents.setdefault((father, mother), []).append(child)
    for kids in parents.values():
        for x, a in enumerate(kids):
            for b in kids[x + 1 :]:
                found.setdefault(frozenset((a, b)), (min(a, b), max(a, b), "siblings", "pedigree"))
    return [
        {
            "a": a,
            "b": b,
            "sample_a": samples[a],
            "sample_b": samples[b],
            "relationship": kind,
            "r": RELATEDNESS[kind],
            "k0": IBD[kind][0],
            "k1": IBD[kind][1],
            "source": source,
        }
        for a, b, kind, source in sorted(found.values())
    ]


def families(n_samples: int, pairs: tuple[tuple[int, int, str], ...] | list) -> np.ndarray:
    """For each pair, the pair and every sample related to either member.

    Rare-variant sharing counts a variant as private to a pair only when no
    one outside this set carries it, so other relatives (a second parent, a
    sibling) neither hide nor fake sharing.

    Returns
    -------
    numpy.ndarray
        bool, shape ``(len(pairs), n_samples)``.
    """
    near = [{i} for i in range(n_samples)]
    for a, b, *_ in pairs:
        near[a].add(b)
        near[b].add(a)
    out = np.zeros((len(pairs), n_samples), dtype=bool)
    for p, (a, b, *_) in enumerate(pairs):
        out[p, list(near[a] | near[b])] = True
    return out


def apply_check(ped: Pedigree, check: PedigreeCheck) -> tuple[Pedigree, dict]:
    """Drop pedigree relationships that the genotypes contradict.

    A trio is excluded when the child's relationship to either parent
    contradicts the pedigree, because transmission assumes the listed
    parents are the biological ones. A sample whose pedigree sex contradicts
    peddy has its sex reset to unknown, so vcq re-infers it from X
    heterozygosity instead of trusting the PED. The founder mask is left as
    is: a wrongly listed child stays a non-founder, which only removes it
    from the frequency classes.

    Returns
    -------
    pedigree, record
        The cleaned pedigree, and a record with ``excluded_trios`` (child,
        father, mother, reason) and ``sex_reset`` (sample names).
    """
    if check.status != "ok":
        return ped, {"excluded_trios": [], "sex_reset": []}
    bad = check.contradicted_pairs
    names = ped.samples
    keep, excluded = [], []
    for child, father, mother in ped.trios.tolist():
        reasons = []
        for parent in (father, mother):
            pair = frozenset((names[child], names[parent]))
            if pair in bad:
                reasons.append(f"{names[child]}-{names[parent]}: {bad[pair]}")
        if reasons:
            excluded.append(
                {"child": names[child], "father": names[father], "mother": names[mother], "reason": "; ".join(reasons)}
            )
        else:
            keep.append((child, father, mother))
    errors = check.sex_errors
    reset = [s for s in names if s in errors]
    sex = ped.sex.copy()
    sex[[s in errors for s in names]] = UNKNOWN_SEX
    cleaned = replace(ped, trios=np.array(keep, dtype=np.int64).reshape(-1, 3), sex=sex)
    return cleaned, {"excluded_trios": excluded, "sex_reset": reset}
