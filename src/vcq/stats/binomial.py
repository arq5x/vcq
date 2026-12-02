"""Binomial probabilities and binomial thinning of a carrier spectrum.

``scipy.stats.binom.pmf`` is accurate but slow on large arrays: it spent
most of a 34-minute exome run evaluating gnomAD carrier spectra. These
functions compute the same quantities from log-gamma terms, sharing the
binomial coefficients across a row of success probabilities.
"""

from __future__ import annotations

import numpy as np
from scipy.special import gammaln, xlog1py, xlogy

#: Rows of the thinning matrix built at a time, to bound memory.
THIN_BLOCK = 512


def binom_pmf(k: np.ndarray, n: int, p: np.ndarray) -> np.ndarray:
    """Binomial probabilities ``P(K = k)`` for ``K ~ Binomial(n, p)``.

    Parameters
    ----------
    k
        Success counts, integers in ``0..n``; broadcast against ``p``.
    n
        Number of trials.
    p
        Success probabilities in ``[0, 1]``.

    Returns
    -------
    Array of the broadcast shape of ``k`` and ``p``. Agrees with
    ``scipy.stats.binom.pmf`` to about 1e-12 relative for ``n`` in the
    thousands (log-gamma rounding).
    """
    k = np.asarray(k)
    log_choose = gammaln(n + 1) - gammaln(k + 1) - gammaln(n - k + 1)
    return np.exp(log_choose + xlogy(k, p) + xlog1py(n - k, -np.asarray(p)))


def thin(spectrum: np.ndarray, miss: float) -> np.ndarray:
    """A carrier spectrum after each carrier is missed with probability ``miss``.

    Missing each true carrier independently turns ``k`` carriers into
    ``Binomial(k, 1 - miss)`` called carriers. Thinning commutes with
    subsampling people and with summing groups, so the spectrum of
    ``Binomial(n, p (1 - miss))`` carriers is the thinned spectrum of
    ``Binomial(n, p)`` carriers: one expected spectrum serves every miss
    rate.

    Parameters
    ----------
    spectrum
        Sites (or sites per Mb) by true carrier count, length ``n + 1``.
    miss
        Probability in ``[0, 1]`` that each carrier is missed.

    Returns
    -------
    Sites by called carrier count, length ``n + 1``. The total is kept:
    sites whose every carrier is missed move to entry 0.
    """
    spectrum = np.asarray(spectrum, dtype=float)
    if miss <= 0.0:
        return spectrum.copy()
    n = len(spectrum) - 1
    counts = np.arange(n + 1)
    log_fact = gammaln(counts + 1.0)
    out = np.zeros(n + 1)
    for start in range(0, n + 1, THIN_BLOCK):
        called = counts[start : start + THIN_BLOCK, None]  # rows: called carriers
        true = counts[None, start:]  # columns: true carriers, at least as many
        lost = true - called
        valid = lost >= 0
        lost = np.where(valid, lost, 0)
        log_p = log_fact[true] - log_fact[called] - log_fact[lost] + xlogy(called, 1.0 - miss) + xlogy(lost, miss)
        out[start : start + THIN_BLOCK] = np.where(valid, np.exp(log_p), 0.0) @ spectrum[start:]
    return out
