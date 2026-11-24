"""Pairwise relatedness from unphased genotypes: KING-robust kinship and IBS counts.

Every pair of samples is compared at once with matrix products over
indicator matrices (het, hom-ref, hom-alt, called), so the cost is a few
BLAS calls rather than a loop over pairs. The estimator is KING-robust
(Manichaikul et al. 2010, Bioinformatics 26:2867), the form PLINK 2 uses:

    phi = (N_het,het - 2 * N_IBS0) / (N_het(a) + N_het(b))

over sites called in both samples, where ``N_IBS0`` counts opposite
homozygotes and ``N_het(x)`` counts x's heterozygous calls. It needs no
allele frequencies, so it holds across ancestries; pairs of different
ancestry read negative. vcq reports relatedness ``2 * phi``: 1 for
duplicates, 0.5 for first-degree, 0.25 for second-degree pairs, the scale
of the thresholds in :mod:`vcq.scan.sketch`.

Pedigree expectations (:func:`pedigree_relations`) come from the PED file
by the standard kinship recursion.

Everything here is pure: arrays and paths in, arrays and dicts out.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache

import numpy as np

#: Sites per block of the matrix products. Bounds memory to four
#: ``(n_samples, SITE_BLOCK)`` float32 indicator matrices at a time.
SITE_BLOCK = 4096


@dataclass(frozen=True)
class PairCounts:
    """Counts for every ordered pair of samples, each shape ``(n, n)``.

    Attributes
    ----------
    n
        Sites called in both samples.
    hethet
        Sites where both are heterozygous.
    ibs0
        Sites where they are opposite homozygotes (share no allele).
    ibs2
        Sites where their genotypes are identical.
    het
        ``het[a, b]``: heterozygous calls of ``a`` at sites called in both.
    """

    n: np.ndarray
    hethet: np.ndarray
    ibs0: np.ndarray
    ibs2: np.ndarray
    het: np.ndarray

    @property
    def relatedness(self) -> np.ndarray:
        """``2 * phi`` (KING-robust), shape ``(n, n)``; ``nan`` where no heterozygous call is shared."""
        denom = self.het + self.het.T
        phi = np.divide(self.hethet - 2 * self.ibs0, denom, out=np.full(denom.shape, np.nan), where=denom > 0)
        return 2 * phi


def pair_counts(genotypes: np.ndarray, block: int = SITE_BLOCK) -> PairCounts:
    """Pairwise genotype-sharing counts for every pair of samples.

    Parameters
    ----------
    genotypes
        Alt-allele counts, shape ``(n_samples, n_sites)``: 0 hom-ref, 1 het,
        2 hom-alt; any other value (3, -1) is missing.
    block
        Sites per block of the matrix products.

    Returns
    -------
    PairCounts
        Exact integer counts, stored as float64, each shape ``(n, n)``.
    """
    g = np.asarray(genotypes)
    n_samples, n_sites = g.shape
    # float32 products are exact while each block's counts stay below 2**24.
    if block >= 2**24:
        raise ValueError("block must be below 2**24 sites")
    shape = (n_samples, n_samples)
    n, hethet, opposite, same, het = (np.zeros(shape) for _ in range(5))
    for start in range(0, n_sites, block):
        part = g[:, start : start + block]
        h = (part == 1).astype(np.float32)
        r = (part == 0).astype(np.float32)
        a = (part == 2).astype(np.float32)
        c = h + r + a
        n += c @ c.T
        hethet += h @ h.T
        opposite += r @ a.T
        same += r @ r.T + a @ a.T
        het += h @ c.T
    ibs0 = opposite + opposite.T
    return PairCounts(n=n, hethet=hethet, ibs0=ibs0, ibs2=same + hethet, het=het)


def _read_ped(path: str) -> dict[str, tuple[str, str | None, str | None]]:
    """PED rows: sample to (family, father, mother); unknown parents as ``None``."""
    rows: dict[str, tuple[str, str | None, str | None]] = {}
    with open(path) as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fam, sid, father, mother, *_ = line.split()
            rows[sid] = (fam, None if father in ("0", "-9") else father, None if mother in ("0", "-9") else mother)
    return rows


def pedigree_relations(path: str, samples: list[str] | tuple[str, ...]) -> tuple[dict, set]:
    """Relatedness the pedigree expects, and its parent-child pairs, among ``samples``.

    Kinship ``phi`` follows the recursion ``phi(x, x) = (1 + phi(f, m)) / 2``
    and, for ``x`` not an ancestor of ``y``, ``phi(x, y) = (phi(f, y) +
    phi(m, y)) / 2``, with an unknown parent contributing 0. People named
    as parents but absent from the VCF still carry relationships (two
    children of an unsequenced couple are siblings).

    Parameters
    ----------
    path
        Six-column PED file.
    samples
        Sample names in VCF order.

    Returns
    -------
    expected, parents
        ``expected``: ``{(i, j): 2 * phi}`` for sample indexes ``i < j`` with
        ``phi > 0``. ``parents``: ``{(i, j)}``, ``i < j``, pairs in which one
        is listed as the other's parent.
    """
    ped = _read_ped(path)
    index = {s: i for i, s in enumerate(samples)}

    def parents_of(x: str) -> tuple[str | None, str | None]:
        row = ped.get(x)
        return (row[1], row[2]) if row else (None, None)

    @lru_cache(maxsize=None)
    def depth(x: str) -> int:
        return max((1 + depth(p) for p in parents_of(x) if p is not None), default=0)

    @lru_cache(maxsize=None)
    def kin(x: str | None, y: str | None) -> float:
        if x is None or y is None:
            return 0.0
        if x == y:
            f, m = parents_of(x)
            return 0.5 * (1.0 + kin(f, m))
        if depth(x) < depth(y):  # recurse on the later generation, which cannot be the other's ancestor
            x, y = y, x
        f, m = parents_of(x)
        return 0.5 * (kin(f, y) + kin(m, y))

    families: dict[str, list[str]] = {}
    for sid, (fam, _, _) in ped.items():
        if sid in index:
            families.setdefault(fam, []).append(sid)
    expected: dict[tuple[int, int], float] = {}
    parent_pairs: set[tuple[int, int]] = set()
    for members in families.values():
        for k, x in enumerate(members):
            for y in members[k + 1 :]:
                i, j = sorted((index[x], index[y]))
                phi = kin(x, y)
                if phi > 0:
                    expected[(i, j)] = 2 * phi
                if y in parents_of(x) or x in parents_of(y):
                    parent_pairs.add((i, j))
    return expected, parent_pairs
