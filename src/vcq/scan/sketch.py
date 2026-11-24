"""Who is in the cohort: pedigree structure and sex.

With a PED file, founders and trios come from the pedigree. Without one,
every sample is treated as unrelated. On real human data a supplied pedigree
is validated with peddy (:func:`peddy_check`), and relationships the
genotypes contradict are dropped (:func:`apply_check`) before the scan, so
pedigree-based estimators never see them (docs/decisions/0003-peddy.md).
"""

from __future__ import annotations

import os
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
    """

    samples: tuple[str, ...]
    founders: np.ndarray
    trios: np.ndarray
    sex: np.ndarray

    @property
    def n_founders(self) -> int:
        return int(self.founders.sum())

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
#: judged. peddy samples ~25,000 sites; far fewer (a targeted panel, a single
#: small contig) makes IBS0 and relatedness noise.
MIN_PEDDY_SITES = 500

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


def judge_pairs(rows: list[dict]) -> list[dict]:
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
        reasons: list[str] = []
        if informative:
            if bool(row.get("parent_error", False)):
                reasons.append(
                    "parent-child in pedigree but not by IBS0"
                    if pedigree_parents
                    else "parent-child by IBS0 but not in pedigree"
                )
            if bool(row.get("sample_duplication_error", False)):
                reasons.append("duplicate samples")
            if abs(diff) > REL_TOLERANCE:
                reasons.append(f"relatedness {rel:.2f}, pedigree expects {expected:.2f}")
        out.append(
            {
                "sample_a": str(row["sample_a"]),
                "sample_b": str(row["sample_b"]),
                "rel": round(rel, 4),
                "pedigree_relatedness": round(expected, 4),
                "rel_difference": round(diff, 4),
                "ibs0": int(row.get("ibs0", 0)),
                "ibs2": int(row.get("ibs2", 0)),
                "n": n,
                "pedigree_parents": pedigree_parents,
                "predicted_parents": bool(row.get("predicted_parents", False)),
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


def peddy_check(vcf_path: str, ped_path: str, genome: GenomeConfig) -> PedigreeCheck:
    """Validate a pedigree against the genotypes with peddy.

    Runs peddy's relatedness check (``Ped.ped_check``) and sex check on the
    VCF and judges each pair and sample with :func:`judge_pairs` and
    :func:`judge_sex`. peddy reads the VCF itself through cyvcf2; vcq code
    does not (docs/decisions/0007-peddy-reads-the-vcf.md).

    Never raises. Returns a skipped check when peddy is not installed, when
    the build has no peddy site list (the simulated build, non-human data),
    when too few of peddy's sites are in the VCF, or when peddy fails.

    Parameters
    ----------
    vcf_path, ped_path
        The VCF and the six-column PED file.
    genome
        The build; selects peddy's site list and the X PAR for the sex check.
    """
    if genome.name not in PEDDY_SITES:
        return PedigreeCheck.skipped(f"peddy's site lists cover human GRCh37/GRCh38 only, not build {genome.name!r}")
    try:
        import peddy
    except ImportError:
        return PedigreeCheck.skipped("peddy is not installed (pip install 'vcq[pedigree]')")

    sites = os.path.join(os.path.dirname(peddy.__file__), PEDDY_SITES[genome.name])
    try:
        ped = peddy.Ped(ped_path)
        pairs = judge_pairs(_records(ped.ped_check(vcf_path, sites=sites)))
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
        sex = judge_sex(_records(ped.sex_check(vcf_path, pars=pars)))
    except Exception as err:
        sex = []
        notes.append(f"peddy sex check failed: {type(err).__name__}: {err}")
    if not sex and not notes:
        notes.append("peddy sex check found no X-chromosome sites")
    return PedigreeCheck(
        status="ok",
        pairs=tuple(p for p in pairs if _keep_pair(p)),
        sex=tuple(sex),
        n_pairs=len(pairs),
        notes=tuple(notes),
    )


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
