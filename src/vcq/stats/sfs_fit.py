"""Goodness of fit between an observed and an expected carrier spectrum.

Pure functions on numpy arrays; nothing here reads a VCF or a bundle.

A carrier spectrum is an array of length ``n + 1`` whose entry ``k`` counts
sites with exactly ``k`` carriers among ``n`` unrelated people. Observed
spectra are site counts; expected spectra are sites per Mb, as returned by an
``ExpectationProvider``.

Three questions, three functions:

* :func:`shape_fit`: is the spectrum the right shape, whatever its total?
  This is sensitive to accuracy (false positives pile up at singletons).
* :func:`scale_fit`: is the total number of variable sites right?
  This is sensitive to completeness.
* :func:`fit_errors`: how much of the misfit do false positives and missed
  genotypes explain?

Sites are linked, so chi-square p-values would be far too small. Use
:func:`block_bootstrap` for intervals and :func:`compare` for two call sets,
both of which resample genomic windows.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass

import numpy as np
from scipy.special import xlogy


def default_bins(n: int) -> list[tuple[int, int]]:
    """Carrier-count bins ``(first, last)``: 1, 2, 3-5, 6-10, ... up to ``n``."""
    edges = [1, 2, 3, 6, 11, 21, 51, 101, 201, 501, 1001]
    starts = [e for e in edges if e <= n]
    return [(a, (starts[i + 1] - 1) if i + 1 < len(starts) else n) for i, a in enumerate(starts)]


def log_bins(n: int, per_decade: int = 8) -> list[tuple[int, int]]:
    """Log-spaced carrier-count bins ``(first, last)`` covering ``1..n``.

    About ``per_decade`` bins per factor of ten, so a larger cohort gets more
    bins but each spans the same share of the log axis; the first bins are
    single counts (1, 2, 3, ...) until the spacing exceeds one. For plotting
    the spectrum as a density (:func:`per_carrier`); the fit keeps
    :func:`default_bins`.
    """
    if n < 1:
        return []
    steps = max(1, int(np.ceil(per_decade * np.log10(n + 1))))
    bins: list[tuple[int, int]] = []
    first, width = 1, 1
    for edge in np.geomspace(1, n + 1, steps + 1)[1:]:
        # Rounding the geometric edges can make a bin narrower than the one
        # before it; never let the width shrink, or the curve gets a kink.
        last = min(n, max(int(round(edge)) - 1, first + width - 1))
        if last < first:
            continue
        bins.append((first, last))
        first, width = last + 1, last - first + 1
        if first > n:
            break
    if first <= n:
        bins[-1] = (bins[-1][0], n)
    return bins


def per_carrier(spectrum: np.ndarray, bins: list[tuple[int, int]]) -> tuple[np.ndarray, np.ndarray]:
    """A spectrum as a density: each bin's mean per carrier count, at the bin's geometric centre.

    Returns
    -------
    centre, density
        Shape ``(len(bins),)`` each: ``sqrt(first * last)`` and the bin's sum
        divided by its width, so bins of any width sit on one smooth curve.
    """
    centre = np.array([np.sqrt(a * b) for a, b in bins])
    width = np.array([b - a + 1 for a, b in bins], dtype=float)
    return centre, bin_spectrum(spectrum, bins) / width


def bin_spectrum(spectrum: np.ndarray, bins: list[tuple[int, int]]) -> np.ndarray:
    """Sum a carrier spectrum into bins. Entry 0 (invariant sites) is dropped."""
    return np.array([spectrum[a : b + 1].sum() for a, b in bins], dtype=float)


@dataclass(frozen=True)
class ShapeFit:
    """Shape comparison of two binned spectra.

    Attributes
    ----------
    kl_bits
        Kullback-Leibler divergence of observed from expected proportions, in
        bits per site. Zero for a perfect fit; does not grow with data size,
        so it is comparable across cohorts.
    g
        The likelihood-ratio statistic ``2 * sum(obs * ln(obs / exp))`` with
        expected scaled to the observed total. Reported for completeness; do
        not read a p-value from it (sites are linked).
    ratio
        Observed over expected proportion in each bin.
    residual
        Pearson residual per bin at the observed total.
    """

    kl_bits: float
    g: float
    ratio: np.ndarray
    residual: np.ndarray


def shape_fit(observed: np.ndarray, expected: np.ndarray) -> ShapeFit:
    """Compare the shapes of two binned spectra, ignoring their totals.

    Parameters
    ----------
    observed
        Site counts per bin.
    expected
        Expected sites per bin, in any consistent unit.
    """
    total = observed.sum()
    scaled = expected * (total / expected.sum())
    g = 2.0 * float(xlogy(observed, observed / scaled).sum())
    return ShapeFit(
        kl_bits=g / (2.0 * total * np.log(2.0)),
        g=g,
        ratio=observed / scaled,
        residual=(observed - scaled) / np.sqrt(scaled),
    )


@dataclass(frozen=True)
class ScaleFit:
    """Total variable sites, observed against expected.

    Attributes
    ----------
    ratio
        Observed over expected variable sites. Below one suggests missed
        variants; above one suggests false positives.
    deviance_per_site
        Poisson deviance of the binned counts divided by the observed total.
        Combines shape and scale misfit; zero for a perfect fit.
    """

    ratio: float
    deviance_per_site: float


def poisson_deviance(observed: np.ndarray, expected: np.ndarray) -> float:
    """Poisson deviance ``2 * sum(obs * ln(obs / exp) - (obs - exp))``."""
    return 2.0 * float((xlogy(observed, observed / expected) - (observed - expected)).sum())


def scale_fit(observed: np.ndarray, expected_per_mb: np.ndarray, mb: float) -> ScaleFit:
    """Compare absolute site counts with the expectation over ``mb`` megabases."""
    expected = expected_per_mb * mb
    return ScaleFit(
        ratio=float(observed.sum() / expected.sum()),
        deviance_per_site=poisson_deviance(observed, expected) / float(observed.sum()),
    )


def fit_errors(
    observed: np.ndarray,
    spectrum_at: Callable[[float], np.ndarray],
    n: int,
    mb: float,
    bins: list[tuple[int, int]] | None = None,
    miss_grid: np.ndarray | None = None,
) -> tuple[float, float]:
    """Fit a false-positive rate and a miss rate to a carrier spectrum.

    The model is ``expected(k) = thinned(k; miss) + e * n * [k == 1]``: each
    true genotype is missed with probability ``miss``, and each person adds
    ``e`` false-positive sites per Mb, each seen in that person alone.

    Parameters
    ----------
    observed
        Observed carrier spectrum (site counts), length ``n + 1``.
    spectrum_at
        ``miss -> expected carrier spectrum per Mb`` (length ``n + 1``), for
        example ``lambda m: provider.carrier_spectrum(n, m)``.
    n, mb
        Number of unrelated people and megabases scanned.
    bins
        Carrier-count bins; the first must be the singleton bin ``(1, 1)``.
    miss_grid
        Candidate miss rates. Default: 0 to 0.5 in steps of 0.005.

    Returns
    -------
    (e, miss)
        False-positive calls per sample per Mb, and the miss rate, at the
        maximum of the Poisson composite likelihood.
    """
    bins = bins or default_bins(n)
    if bins[0] != (1, 1):
        raise ValueError("the first bin must be the singleton bin (1, 1)")
    grid = np.linspace(0.0, 0.5, 101) if miss_grid is None else miss_grid
    obs = bin_spectrum(observed, bins)
    best = (np.inf, 0.0, 0.0)
    for miss in grid:
        exp = bin_spectrum(spectrum_at(float(miss)), bins) * mb
        # Given miss, e only moves the singleton bin, whose Poisson optimum is exact.
        extra = max(0.0, obs[0] - exp[0])
        exp[0] += extra
        deviance = poisson_deviance(obs, exp)
        if deviance < best[0]:
            best = (deviance, extra / (n * mb), float(miss))
    return best[1], best[2]


def block_bootstrap(
    windows: np.ndarray,
    statistic: Callable[[np.ndarray], float],
    replicates: int = 200,
    seed: int = 0,
) -> tuple[float, float, float]:
    """Point estimate and 95% interval of a statistic by resampling windows.

    Parameters
    ----------
    windows
        Per-window carrier spectra (site counts), shape ``(windows, n + 1)``.
        Windows should be long enough to break linkage (1 Mb or more) and
        of equal length, so a resample covers the same total length.
    statistic
        Maps a summed carrier spectrum to a number.

    Returns
    -------
    (value, low, high)
        The statistic on all windows and its 2.5% and 97.5% bootstrap quantiles.
        The interval reflects sampling of the genome, not noise in the
        reference panel.
    """
    rng = np.random.default_rng(seed)
    count = len(windows)
    draws = [statistic(windows[rng.integers(0, count, count)].sum(axis=0)) for _ in range(replicates)]
    low, high = np.quantile(draws, [0.025, 0.975])
    return float(statistic(windows.sum(axis=0))), float(low), float(high)


@dataclass(frozen=True)
class Comparison:
    """Which of two call sets fits the expectation better.

    Attributes
    ----------
    delta
        Deviance per Mb of call set B minus that of call set A. Positive
        means A fits better.
    low, high
        95% paired block-bootstrap interval for ``delta``.
    support_a
        Fraction of bootstrap resamples in which A fits better.
    """

    delta: float
    low: float
    high: float
    support_a: float


def compare(
    windows_a: np.ndarray,
    windows_b: np.ndarray,
    expected_per_mb: np.ndarray,
    window_mb: float,
    bins: list[tuple[int, int]] | None = None,
    replicates: int = 200,
    seed: int = 0,
) -> Comparison:
    """Compare two call sets made on the same samples and the same windows.

    Windows are resampled in pairs, so shared biology and shared panel
    mismatch cancel and only the difference between the call sets remains.
    """
    if windows_a.shape != windows_b.shape:
        raise ValueError("both call sets must cover the same windows and samples")
    bins = bins or default_bins(windows_a.shape[1] - 1)
    exp = bin_spectrum(expected_per_mb, bins)

    def delta(index: np.ndarray) -> float:
        mb = len(index) * window_mb
        dev = [poisson_deviance(bin_spectrum(w[index].sum(axis=0), bins), exp * mb) for w in (windows_a, windows_b)]
        return (dev[1] - dev[0]) / mb

    rng = np.random.default_rng(seed)
    count = len(windows_a)
    draws = np.array([delta(rng.integers(0, count, count)) for _ in range(replicates)])
    low, high = np.quantile(draws, [0.025, 0.975])
    return Comparison(delta(np.arange(count)), float(low), float(high), float((draws > 0).mean()))
