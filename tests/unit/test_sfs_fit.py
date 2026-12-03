"""Unit tests for the goodness-of-fit functions (fast)."""

import numpy as np
import pytest

from vcq.stats.sfs_fit import (
    bin_spectrum,
    block_bootstrap,
    compare,
    default_bins,
    fit_errors,
    log_bins,
    per_carrier,
    poisson_deviance,
    scale_fit,
    shape_fit,
)

N, MB = 40, 50.0


def truth(miss: float = 0.0) -> np.ndarray:
    """A 1/k-like carrier spectrum per Mb, thinned so that missed genotypes shift mass down."""
    k = np.arange(N + 1, dtype=float)
    base = np.zeros(N + 1)
    base[1:] = 300.0 / k[1:] ** 1.3
    if miss == 0:
        return base
    from scipy.stats import binom

    return np.array([(base * binom.pmf(j, k.astype(int), 1 - miss)).sum() for j in range(N + 1)])


def test_default_bins_cover_every_count_once():
    for n in (1, 2, 7, 40, 5000):
        bins = default_bins(n)
        covered = [k for a, b in bins for k in range(a, b + 1)]
        assert covered == list(range(1, n + 1))


def test_shape_fit_is_zero_for_proportional_spectra():
    exp = bin_spectrum(truth(), default_bins(N))
    fit = shape_fit(exp * 7.0, exp)
    assert fit.kl_bits == pytest.approx(0.0, abs=1e-12)
    assert np.allclose(fit.ratio, 1.0)


def test_shape_fit_flags_a_singleton_excess():
    exp = bin_spectrum(truth(), default_bins(N))
    obs = exp.copy()
    obs[0] *= 1.5
    fit = shape_fit(obs, exp)
    assert fit.kl_bits > 0 and fit.ratio[0] > 1 and fit.residual[0] > 0


def test_scale_fit_reports_the_total_ratio():
    exp = bin_spectrum(truth(), default_bins(N))
    fit = scale_fit(exp * MB * 0.9, exp, MB)
    assert fit.ratio == pytest.approx(0.9)
    assert fit.deviance_per_site > 0
    assert poisson_deviance(exp, exp) == pytest.approx(0.0)


@pytest.mark.parametrize("fp, miss", [(0.0, 0.0), (4.0, 0.0), (0.0, 0.1), (6.0, 0.2)])
def test_fit_errors_recovers_injected_rates(fp, miss):
    rng = np.random.default_rng(3)
    mean = truth(miss) * MB
    mean[1] += fp * N * MB
    observed = rng.poisson(mean)
    e, m = fit_errors(observed, truth, N, MB)
    assert e == pytest.approx(fp, abs=0.5)
    assert m == pytest.approx(miss, abs=0.02)


def test_fit_errors_needs_a_singleton_bin():
    with pytest.raises(ValueError):
        fit_errors(truth(), truth, N, MB, bins=[(1, 2), (3, N)])


def test_block_bootstrap_interval_contains_the_estimate():
    rng = np.random.default_rng(5)
    windows = rng.poisson(truth(), size=(30, N + 1))
    value, low, high = block_bootstrap(windows, lambda s: float(s[1] / s[1:].sum()))
    assert low <= value <= high and high - low < 0.1


def test_compare_prefers_the_cleaner_call_set():
    rng = np.random.default_rng(7)
    clean = rng.poisson(truth(), size=(30, N + 1))
    noisy = clean.copy()
    noisy[:, 1] += rng.poisson(5.0 * N, size=30)
    result = compare(clean, noisy, truth(), window_mb=1.0)
    assert result.delta > 0 and result.low > 0 and result.support_a == 1.0
    flipped = compare(noisy, clean, truth(), window_mb=1.0)
    assert flipped.delta == pytest.approx(-result.delta)


def test_compare_rejects_mismatched_windows():
    with pytest.raises(ValueError):
        compare(np.zeros((3, 5)), np.zeros((4, 5)), np.ones(5), 1.0)


@pytest.mark.parametrize("n", [1, 2, 9, 60, 2723, 20000])
def test_log_bins_tile_one_to_n_with_widths_that_never_shrink(n):
    bins = log_bins(n)
    assert bins[0][0] == 1 and bins[-1][1] == n
    assert all(b[0] == a[1] + 1 for a, b in zip(bins, bins[1:]))  # contiguous, no gaps
    widths = [b - a + 1 for a, b in bins]
    assert all(w2 >= w1 for w1, w2 in zip(widths, widths[1:]))
    assert len(bins) <= 8 * np.log10(n + 1) + 1  # grows with log n, not with n


def test_per_carrier_density_is_flat_for_a_flat_spectrum_and_keeps_totals():
    n = 500
    bins = log_bins(n)
    centre, density = per_carrier(np.r_[0.0, np.full(n, 2.0)], bins)
    assert np.allclose(density, 2.0)
    assert all(a <= c <= b for c, (a, b) in zip(centre, bins))
    spectrum = 1.0 / np.arange(1, n + 1)
    _, density = per_carrier(np.r_[0.0, spectrum], bins)
    widths = np.array([b - a + 1 for a, b in bins])
    assert (density * widths).sum() == pytest.approx(spectrum.sum())
    assert (np.diff(density) < 0).all()  # a 1/k spectrum falls smoothly
