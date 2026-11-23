"""Who is in the cohort: pedigree structure and sex.

With a PED file, founders and trios come from the pedigree. Without one,
every sample is treated as unrelated. On real human data a supplied pedigree
should also be validated with peddy; :func:`peddy_check` is the hook for that
(see docs/decisions/0003-peddy.md).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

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


def peddy_check(vcf_path: str, ped_path: str) -> dict | None:
    """Validate a pedigree with peddy, if peddy is installed.

    Returns peddy's relatedness and sex-check summaries, or ``None`` when
    peddy is unavailable. Not exercised by the simulated test data, because
    peddy's site lists are specific to human builds.

    TODO(phase 1, Claude Code): call ``peddy.Ped(...).relatedness(...)`` and
    ``sex_check(...)``, exclude pairs that contradict the pedigree, and record
    the result in ``RunResult``. See docs/MOVING_TO_CLAUDE_CODE.md.
    """
    try:
        import peddy  # noqa: F401
    except ImportError:
        return None
    return None
