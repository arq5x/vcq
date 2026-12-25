"""Who is in the cohort: pedigree structure and sex.

With a PED file, founders and trios come from the pedigree. Without one,
every sample is treated as unrelated. On real human data relatedness is
checked from the genotypes (:func:`relatedness_check`, KING-robust), and
relationships the genotypes contradict are dropped (:func:`apply_check`)
before the scan, so pedigree-based estimators never see them
(docs/decisions/0014-own-relatedness.md).
"""

from __future__ import annotations

from dataclasses import dataclass, replace

import numpy as np

from vcq.scan.ancestry import UNKNOWN

#: Sharing's background uses the partner's ancestry group only when it has at
#: least this many samples outside the pair's family, as outlier flags do.
MIN_BACKGROUND_GROUP = 10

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
    labels
        Predicted ancestry label per sample, or ``None`` when ancestry was
        not projected. Sharing's background uses it
        (:func:`sharing_background`).
    sex_contradicted
        Boolean mask of the samples whose pedigree sex the X genotypes
        contradicted (:func:`reset_contradicted_sex`), or ``None`` for none.
    """

    samples: tuple[str, ...]
    founders: np.ndarray
    trios: np.ndarray
    sex: np.ndarray
    spectrum: np.ndarray | None = None
    strata: dict[str, np.ndarray] | None = None
    relatives: tuple[tuple[int, int, str], ...] = ()
    labels: np.ndarray | None = None
    sex_contradicted: np.ndarray | None = None

    @property
    def males(self) -> np.ndarray:
        """Boolean mask of the samples whose het X calls count as errors (docs/decisions/0041).

        Those read as male, less any whose pedigree says otherwise: a woman
        with few X hets reads as male, and all of her X hets are real.
        """
        males = self.sex == MALE
        return males if self.sex_contradicted is None else males & ~self.sex_contradicted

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
# Relatedness and pedigree validation (docs/decisions/0014-own-relatedness.md).
# --------------------------------------------------------------------------

#: Largest gap between observed and pedigree-expected relatedness that is
#: still consistent. 0.17 is about half the step between first- and
#: second-degree relatives (0.5, 0.25), the threshold peddy also used.
REL_TOLERANCE = 0.17

#: Fewest sites called in both samples for a pair to be judged. The
#: reference site lists hold ~24,000 sites genome-wide. A single chromosome
#: gives a few hundred linked sites: on 1000 Genomes chr22 (577 sites) the
#: relatedness of unrelated pairs spread from about -0.5 to +0.4, so a pair
#: is judged only with genome-wide data (the same bar as ancestry).
MIN_RELATEDNESS_SITES = 5000

#: Genotypes with FORMAT/DP below this are not used for relatedness (peddy's
#: default): a low-depth het read as a homozygote creates false IBS0.
MIN_RELATEDNESS_DEPTH = 5

#: A contaminated sample is het at many sites where it is truly
#: homozygous, so it has almost no opposite homozygotes with anyone and
#: KING-robust reads it as related to everyone. Its pairs are not judged
#: when both of these hold (docs/decisions/0014); each alone has an
#: innocent cause.
#:
#: * Het share at the reference sites above EXCESS_HET_RATIO times its
#:   ancestry group's median. Admixture alone also does this: two admixed
#:   1000 Genomes AFR samples read 1.16 and 1.28.
#: * Median relatedness to the other members of its group above
#:   EXCESS_MEDIAN_REL. A cohort that is mostly one large family also does
#:   this. Unrelated samples sit near or below zero: at most 0.055 on one
#:   2,924-sample exome cohort, whose six contaminated samples (het 1.43 to
#:   1.68 times the median) read 0.23 to 0.29.
EXCESS_HET_RATIO = 1.10
EXCESS_MEDIAN_REL = REL_TOLERANCE / 2

#: Relatedness above which two samples are the same person.
DUPLICATE_REL = 0.85
#: Relatedness above which a pair is first-degree (parent-child or siblings).
FIRST_DEGREE_REL = 0.35
#: Largest share of sites with opposite homozygotes (IBS0) for a first-degree
#: pair to be parent-child. A parent and child share an allele at every
#: site, so IBS0 is zero apart from genotyping error; full siblings share no
#: allele identical by descent at a quarter of sites, so their IBS0 rate is
#: about a quarter of an unrelated pair's (~0.6-0.8% at the reference sites).
#: Half the sibling rate separates them.
PARENT_IBS0 = 0.003

#: Het share of non-PAR X genotypes below which a sample is called male
#: (as :func:`infer_sex`), and the fewest X genotypes to call either sex.
MALE_X_HET = 0.25
MIN_X_GENOTYPES = 20

_SEX_NAMES = {MALE: "male", FEMALE: "female", UNKNOWN_SEX: "unknown"}
@dataclass(frozen=True)
class PedigreeCheck:
    """Outcome of validating the pedigree against the genotypes.

    Attributes
    ----------
    status
        ``"ok"`` when relatedness was checked, ``"skipped"`` otherwise (see ``reason``).
    reason
        Why the check was skipped; empty when it ran.
    pairs
        Judged sample pairs (see :func:`judge_pairs`). Only pairs the
        pedigree relates, or that contradict it, are kept, so the record
        stays small for large cohorts.
    sex
        Sex-check rows (see :func:`sex_check`), one per sample; filled in
        after the scan, which counts the X genotypes.
    n_pairs
        Pairs compared, before trimming to ``pairs``.
    excess_het
        Samples whose pairs were not judged because of excess
        heterozygosity and relatedness to most of their group, the signature
        of contamination (:data:`EXCESS_HET_RATIO`): ``sample``,
        ``het_ratio`` (het share over the group median), ``median_rel``
        (median relatedness to the rest of the group) and ``group``.
    notes
        Non-fatal problems, for example a sex check that found no X sites.
    """

    status: str
    reason: str = ""
    pairs: tuple[dict, ...] = ()
    sex: tuple[dict, ...] = ()
    n_pairs: int = 0
    excess_het: tuple[dict, ...] = ()
    notes: tuple[str, ...] = ()
    ped_issues: tuple[dict, ...] = ()

    @classmethod
    def skipped(cls, reason: str) -> "PedigreeCheck":
        return cls(status="skipped", reason=reason)

    @property
    def contradicted_pairs(self) -> dict[frozenset[str], str]:
        """Unordered sample pairs whose relatedness contradicts the pedigree, with reasons."""
        return {frozenset((p["sample_a"], p["sample_b"])): p["reason"] for p in self.pairs if p["contradicts"]}

    @property
    def unchecked_parent_pairs(self) -> dict[frozenset[str], str]:
        """Parent-child pairs of the pedigree with too few usable sites to judge, with reasons.

        Pairs left unjudged for excess heterozygosity are not included: that
        sample's genotypes are kept (decision 0014).
        """
        return {
            frozenset((p["sample_a"], p["sample_b"])): p["reason"]
            for p in self.pairs
            if p.get("pedigree_parents") and not p["informative"] and p["n"] < MIN_RELATEDNESS_SITES
        }

    @property
    def sex_errors(self) -> set[str]:
        """Samples whose pedigree sex disagrees with the sex their X genotypes give."""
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
            "excess_het": list(self.excess_het),
            "notes": list(self.notes),
            "ped_issues": list(self.ped_issues),
        }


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

    A pair contradicts the pedigree when it was compared at at least
    :data:`MIN_RELATEDNESS_SITES` sites and any of these holds:

    * ``parent_error``: the pedigree calls them parent and child but IBS0 is
      too high, or IBS0 says parent and child and the pedigree does not;
    * ``sample_duplication_error``: the two samples are the same individual;
    * observed relatedness differs from the pedigree's expectation by more
      than :data:`REL_TOLERANCE`.

    Parameters
    ----------
    rows
        Pair rows (:func:`relatedness_check` builds them): ``sample_a``,
        ``sample_b``, ``rel``, ``ibs0``, ``ibs2``, ``n``,
        ``pedigree_relatedness``, ``pedigree_parents``, and optionally
        ``sample_duplication_error`` and ``rel_difference`` (pedigree minus
        observed relatedness), and ``excess_het`` (``True`` when either
        sample has excess heterozygosity; the pair is then not judged).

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
        excess_het = bool(row.get("excess_het", False))
        informative = n >= MIN_RELATEDNESS_SITES and not excess_het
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
                "reason": "; ".join(reasons)
                or (
                    "not judged: excess heterozygosity"
                    if excess_het
                    else ""
                    if informative
                    else f"not judged: {n:,} usable sites, {MIN_RELATEDNESS_SITES:,} needed"
                ),
            }
        )
    return out


def sex_check(samples, ped_sex: np.ndarray, x_het: np.ndarray, x_homalt: np.ndarray) -> list[dict]:
    """Compare each sample's pedigree sex with the sex its X genotypes give.

    Males are hemizygous on non-PAR X, so almost all their X genotypes are
    homozygous. A sample is called male when hets are below
    :data:`MALE_X_HET` of its X genotypes, female otherwise, and unknown
    with fewer than :data:`MIN_X_GENOTYPES`. A contradiction needs both a
    known pedigree sex and a called sex.

    Parameters
    ----------
    samples
        Sample names, shape ``(n,)``.
    ped_sex
        Pedigree sex codes (``MALE``, ``FEMALE``, ``UNKNOWN_SEX``), shape ``(n,)``.
    x_het, x_homalt
        Het and hom-alt genotypes on non-PAR X per sample, shape ``(n,)``
        (``Counters.x_het``, ``Counters.x_homalt``).

    Returns
    -------
    list of dict
        ``sample``, ``ped_sex``, ``predicted_sex``, ``het_ratio`` (X het
        over hom-alt genotypes, as peddy reported it; ``None`` without
        hom-alt calls), and ``contradicts``.
    """
    called = infer_sex(np.asarray(x_het), np.asarray(x_homalt), np.zeros(len(samples), dtype=np.int8))
    out = []
    for name, ped, predicted, het, hom in zip(samples, np.asarray(ped_sex).tolist(), called.tolist(),
                                              np.asarray(x_het).tolist(), np.asarray(x_homalt).tolist()):
        out.append(
            {
                "sample": str(name),
                "ped_sex": _SEX_NAMES.get(ped, "unknown"),
                "predicted_sex": _SEX_NAMES[predicted],
                "het_ratio": round(het / hom, 4) if hom else None,
                "contradicts": ped != UNKNOWN_SEX and predicted != UNKNOWN_SEX and ped != predicted,
            }
        )
    return out


def _keep_pair(pair: dict) -> bool:
    return pair["contradicts"] or pair["pedigree_parents"] or pair["pedigree_relatedness"] > 0


def het_ratio(genotypes: np.ndarray, group: np.ndarray | None = None) -> np.ndarray:
    """Each sample's het share over the median het share of its group.

    Parameters
    ----------
    genotypes
        Alt-allele counts at the reference sites, shape ``(n, n_sites)``;
        any value outside 0-2 is missing.
    group
        Comparison group per sample, shape ``(n,)``
        (:func:`vcq.scan.ancestry.groups`). Group 0 is compared with the
        whole cohort, every other group with its own members, because
        heterozygosity at the reference sites differs by ancestry. ``None``
        puts everyone in group 0.

    Returns
    -------
    numpy.ndarray
        Float ratio per sample, shape ``(n,)``; ``nan`` for a sample with
        no called site or a group whose median is zero.
    """
    g = np.asarray(genotypes)
    called = ((g >= 0) & (g <= 2)).sum(axis=1)
    share = np.divide((g == 1).sum(axis=1), called, out=np.full(len(g), np.nan), where=called > 0)
    group = np.zeros(len(g), dtype=np.int64) if group is None else np.asarray(group)
    median = np.full(len(g), np.nanmedian(share) if np.isfinite(share).any() else np.nan)
    for k in np.unique(group):
        if k != 0:
            members = group == k
            median[members] = np.nanmedian(share[members])
    return np.divide(share, median, out=np.full(len(g), np.nan), where=median > 0)


def median_relatedness(rel: np.ndarray, group: np.ndarray | None = None) -> np.ndarray:
    """Each sample's median relatedness to the other members of its group.

    Parameters
    ----------
    rel
        Pairwise relatedness, shape ``(n, n)``; ``nan`` where undefined.
    group
        Comparison group per sample, shape ``(n,)``, as in :func:`het_ratio`;
        group 0 is compared with every other sample.

    Returns
    -------
    numpy.ndarray
        Shape ``(n,)``; ``nan`` for a sample with no defined pair.
    """
    n = len(rel)
    group = np.zeros(n, dtype=np.int64) if group is None else np.asarray(group)
    r = np.array(rel, dtype=float)
    np.fill_diagonal(r, np.nan)
    out = np.full(n, np.nan)
    for i in range(n):
        row = r[i] if group[i] == 0 else r[i, group == group[i]]
        if np.isfinite(row).any():
            out[i] = np.nanmedian(row)
    return out


def relatedness_check(
    samples,
    genotypes: np.ndarray,
    ped_path: str | None = None,
    group: np.ndarray | None = None,
    group_names: list[str] | None = None,
) -> PedigreeCheck:
    """Relatedness of every pair, judged against the pedigree (or against none).

    KING-robust relatedness and IBS counts (:mod:`vcq.scan.kinship`) at the
    reference sites, judged with :func:`judge_pairs`. Without a PED
    (``ped_path`` is ``None``) every sample is taken as unrelated, so any
    related pair or duplicate is reported as an unexpected relationship
    (docs/decisions/0011); nothing is excluded for it.

    Only pairs that can matter are judged: those the pedigree relates and
    those with relatedness above :data:`REL_TOLERANCE`. Every other pair is
    consistent with the pedigree by construction and is counted in
    ``n_pairs`` only. The sex check runs after the scan (:func:`sex_check`).

    Pairs with a sample that looks contaminated (excess heterozygosity and
    elevated relatedness to most of its group; :data:`EXCESS_HET_RATIO`) are
    not judged: they neither contradict the pedigree nor count as relatives
    (docs/decisions/0014). Those samples are listed in ``excess_het``.

    Parameters
    ----------
    samples
        Sample names in VCF order, shape ``(n,)``.
    genotypes
        Alt-allele counts at the reference sites, shape ``(n, n_sites)``;
        3 (or any value outside 0-2) is missing.
    ped_path
        Six-column PED file, or ``None``.
    group, group_names
        Ancestry comparison group per sample, shape ``(n,)``, and the group
        names (:func:`vcq.scan.ancestry.groups`). ``None`` compares every
        sample with the whole cohort.

    Returns
    -------
    PedigreeCheck
        Skipped when no pair was compared at :data:`MIN_RELATEDNESS_SITES`
        sites.
    """
    from vcq.scan.kinship import pair_counts, pedigree_relations

    n = len(samples)
    if n < 2:
        return PedigreeCheck.skipped("fewer than two samples")
    counts = pair_counts(genotypes)
    upper = np.triu(np.ones((n, n), dtype=bool), k=1)
    if not (counts.n[upper] >= MIN_RELATEDNESS_SITES).any():
        return PedigreeCheck.skipped(
            f"too few reference sites in the VCF to judge relatedness (need {MIN_RELATEDNESS_SITES} per pair)"
        )
    expected, parent_pairs = pedigree_relations(ped_path, samples) if ped_path else ({}, set())
    rel = counts.relatedness
    ratio = het_ratio(genotypes, group)
    typical = median_relatedness(rel, group)
    flagged = (np.nan_to_num(ratio, nan=0.0) > EXCESS_HET_RATIO) & (
        np.nan_to_num(typical, nan=0.0) > EXCESS_MEDIAN_REL
    )
    names = group_names or ["cohort"]
    group_of = np.zeros(n, dtype=np.int64) if group is None else np.asarray(group)
    candidates = upper & (np.nan_to_num(rel, nan=0.0) > REL_TOLERANCE)
    for i, j in set(expected) | parent_pairs:
        candidates[i, j] = True
    rows = [
        {
            "sample_a": samples[i],
            "sample_b": samples[j],
            "rel": float(np.nan_to_num(rel[i, j])),
            "ibs0": int(counts.ibs0[i, j]),
            "ibs2": int(counts.ibs2[i, j]),
            "n": int(counts.n[i, j]),
            "pedigree_relatedness": expected.get((i, j), 0.0),
            "pedigree_parents": (i, j) in parent_pairs,
            "excess_het": bool(flagged[i] or flagged[j]),
        }
        for i, j in zip(*np.nonzero(candidates))
    ]
    pairs = judge_pairs(rows, pedigree_supplied=ped_path is not None)
    return PedigreeCheck(
        status="ok",
        pairs=tuple(p for p in pairs if _keep_pair(p)),
        n_pairs=n * (n - 1) // 2,
        excess_het=tuple(
            {
                "sample": str(samples[i]),
                "het_ratio": round(float(ratio[i]), 3),
                "median_rel": round(float(typical[i]), 3),
                "group": names[group_of[i]],
            }
            for i in np.flatnonzero(flagged)
        ),
    )


#: Relationships that keep a pair out of the carrier spectrum together
#: (docs/decisions/0012). Third-degree and more distant relatives are not
#: resolved at the ~24,000 reference sites.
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


def sharing_background(family: np.ndarray, pairs, labels: np.ndarray | None) -> tuple[np.ndarray, np.ndarray]:
    """Whose allele frequency gives each pair's chance sharing (docs/decisions/0038).

    A relative receives an allele not shared by descent from their own
    ancestry group, so its frequency there is the one to subtract. Direction
    0 of a pair ``(a, b)`` reads ``b`` as the partner, direction 1 ``a``.

    Parameters
    ----------
    family
        :func:`families` of ``pairs``.
    pairs
        ``(index_a, index_b, relationship)`` tuples.
    labels
        Ancestry label per sample, or ``None``.

    Returns
    -------
    (reference, n)
        Both of shape ``(len(pairs), 2)``. ``reference`` is the partner's
        label, or ``None`` for everyone outside the family: with no label,
        or fewer than :data:`MIN_BACKGROUND_GROUP` such samples outside the
        family. ``n`` is the number of samples it covers.
    """
    outside = ~family
    n = np.repeat(outside.sum(axis=1).astype(np.int64)[:, None], 2, axis=1)
    reference = np.full((len(pairs), 2), None, dtype=object)
    if labels is None:
        return reference, n
    labels = np.asarray(labels)
    size = {lab: (outside & (labels == lab)).sum(axis=1) for lab in set(labels.tolist()) - {UNKNOWN}}
    for p, (a, b, *_) in enumerate(pairs):
        for direction, partner in enumerate((b, a)):
            label = str(labels[partner])
            if label in size and size[label][p] >= MIN_BACKGROUND_GROUP:
                reference[p, direction], n[p, direction] = label, size[label][p]
    return reference, n


def apply_check(ped: Pedigree, check: PedigreeCheck) -> tuple[Pedigree, dict]:
    """Drop pedigree relationships that the genotypes contradict.

    A trio is excluded when the child's relationship to either parent
    contradicts the pedigree, because transmission assumes the listed
    parents are the biological ones, or cannot be checked because one of
    the pair has too few usable relatedness sites (decision 0032): such a
    sample has few confident genotypes, and its many uncalled or wrongly
    hom-ref sites read as transmissions from the other parent. A sample whose pedigree sex contradicts
    its X genotypes has its sex reset to unknown, so vcq re-infers it from X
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
    bad = {**check.unchecked_parent_pairs, **check.contradicted_pairs}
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
    cleaned, reset = reset_contradicted_sex(replace(ped, trios=np.array(keep, dtype=np.int64).reshape(-1, 3)), check)
    return cleaned, {"excluded_trios": excluded, "sex_reset": reset}


def reset_contradicted_sex(ped: Pedigree, check: PedigreeCheck) -> tuple[Pedigree, list[str]]:
    """Reset to unknown the sex of samples whose pedigree sex the X genotypes contradict.

    The sex check needs the scan's X counts, so the run calls this after the
    scan (``check.sex`` is empty before it). They stay marked in
    ``Pedigree.sex_contradicted``, which keeps them out of ``Pedigree.males``.
    Returns the pedigree and the names reset.
    """
    errors = check.sex_errors
    if not errors:
        return ped, []
    contradicted = np.array([s in errors for s in ped.samples])
    sex = np.where(contradicted, UNKNOWN_SEX, ped.sex).astype(ped.sex.dtype)
    return replace(ped, sex=sex, sex_contradicted=contradicted), [s for s in ped.samples if s in errors]
