"""The carrier spectrum of a neutral population of constant size.

Under the standard neutral model with a constant population size, the
expected number of sites where ``j`` of ``2n`` sampled chromosomes carry the
derived allele is ``theta / j`` (Fu 1995). vcq counts carriers (people with
at least one non-reference allele), not alleles, so the allele spectrum is
mapped to carriers by pairing the ``2n`` chromosomes at random into ``n``
people (Hardy-Weinberg). The non-reference allele is taken as the derived
one, which is true at most sites.

Pure functions on numpy arrays; this module is a reference shape to draw
beside the bundle's expectation, not an estimator.
"""

from __future__ import annotations

import numpy as np
from scipy.special import gammaln


def carriers_given_alleles(n: int, c: int) -> np.ndarray:
    """P(``c`` carriers | ``j`` alternate alleles among ``n`` diploid people), for ``j = c .. 2c``.

    ``h = j - c`` of the ``c`` carriers are homozygous and ``c - h`` are
    heterozygous; each heterozygote's allele sits on one of two chromosomes.

    Returns
    -------
    numpy.ndarray
        Shape ``(c + 1,)``; entry ``h`` is the probability for ``j = c + h``.
    """
    h = np.arange(c + 1)
    j = c + h
    log_p = _log_choose(n, h) + _log_choose(n - h, c - h) + (c - h) * np.log(2.0) - _log_choose(2 * n, j)
    return np.exp(log_p)


def neutral_carrier_spectrum(n: int) -> np.ndarray:
    """Expected carrier spectrum of ``n`` people under neutrality and constant size, per unit theta.

    Parameters
    ----------
    n
        Number of unrelated diploid people.

    Returns
    -------
    numpy.ndarray
        Shape ``(n + 1,)``; entry ``k`` is the expected number of sites with
        ``k`` carriers per unit theta. Entry 0 is zero. The entries sum to
        Watterson's ``a = sum(1 / j for j in 1 .. 2n - 1)``.
    """
    out = np.zeros(n + 1)
    for c in range(1, n + 1):
        j = np.arange(c, 2 * c + 1)
        weight = np.where(j < 2 * n, 1.0 / j, 0.0)  # j = 2n is fixed, not segregating
        out[c] = float((weight * carriers_given_alleles(n, c)).sum())
    return out


def segregating_sites(n: int) -> float:
    """Expected variable sites among ``n`` people per unit theta: Watterson's ``a = sum(1 / j, j < 2n)``."""
    return float((1.0 / np.arange(1, 2 * n)).sum())


def private_sites(n: int) -> float:
    """Expected sites carried by exactly one of ``n`` people per unit theta (the singleton class).

    One carrier holds one allele (heterozygous) or two (homozygous), so only
    ``j = 1`` and ``j = 2`` contribute.
    """
    j = np.array([1, 2])
    weight = np.where(j < 2 * n, 1.0 / j, 0.0)
    return float((weight * carriers_given_alleles(n, 1)).sum())


def theta_from_shared(observed: np.ndarray) -> float:
    """Watterson's theta from sites with two or more carriers (Achaz 2008).

    False positives are almost all singletons, so they would inflate theta
    from all sites.

    Parameters
    ----------
    observed
        Observed carrier spectrum over ``n`` people, shape ``(n + 1,)``, any unit.

    Returns
    -------
    float
        Theta in the unit of ``observed``; zero if fewer than two people.
    """
    n = len(observed) - 1
    shared = segregating_sites(n) - private_sites(n) if n >= 2 else 0.0
    return float(observed[2:].sum() / shared) if shared > 0 else 0.0


def scale_to_shared(neutral: np.ndarray, observed: np.ndarray) -> np.ndarray:
    """``neutral`` (per unit theta) times :func:`theta_from_shared` of ``observed``; same shape and length."""
    return neutral * theta_from_shared(observed)


def _log_choose(a: int | np.ndarray, b: int | np.ndarray) -> np.ndarray:
    return gammaln(np.asarray(a) + 1.0) - gammaln(np.asarray(b) + 1.0) - gammaln(np.asarray(a) - np.asarray(b) + 1.0)
