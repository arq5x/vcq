"""Unit tests: pure functions against hand-computable cases."""

from __future__ import annotations

from itertools import combinations

import numpy as np
import pytest

from vcq.estimators.allele_fraction import default_error_shape, mixture_fraction
from vcq.estimators.base import Dependence, Estimate, Quantity, mean_interval, wilson
from vcq.estimators.controls import classify
from vcq.estimators.rarefaction import MISS_GRID, fit_curve
from vcq.expectations.empirical import observed_sites, subsample_pmf


def make(value, low, high, quantity=Quantity.FP_PER_MB, demography=Dependence.NONE, name="x"):
    return Estimate(name, quantity, value, low, high, 100, demography, "")


# ---------------------------------------------------------------- rarefaction
def test_observed_sites_matches_brute_force():
    """The hypergeometric shortcut equals enumerating every subsample."""
    carriers_per_site = [1, 1, 2, 3, 5]
    n_people = 6
    hist = np.bincount(carriers_per_site, minlength=n_people + 1)
    for n in (1, 2, 4, 6):
        expected = 0.0
        subsets = list(combinations(range(n_people), n))
        for c in carriers_per_site:  # carriers are people 0..c-1
            expected += sum(any(p < c for p in s) for s in subsets) / len(subsets)
        assert observed_sites(hist, np.array([n]))[0] == pytest.approx(expected)


def test_subsample_pmf_columns_are_distributions():
    pmf = subsample_pmf(20, 7)
    assert pmf.shape == (8, 21)
    assert np.allclose(pmf.sum(axis=0), 1.0)


def test_fit_curve_recovers_known_parameters():
    """A synthetic curve built from the model returns its own parameters."""
    n = np.array([1, 2, 5, 10, 20, 50, 100])
    truth = 700 * np.log1p(n) + 300
    # Thinning removes a share of sites that shrinks as n grows.
    thinned = np.stack([truth * (1 - m / np.sqrt(n)) for m in MISS_GRID])
    observed = thinned[20] + 12.0 * n          # miss = MISS_GRID[20] = 0.10, e = 12
    e, miss = fit_curve(n, observed, thinned)
    assert e == pytest.approx(12.0, rel=1e-6)
    assert miss == pytest.approx(0.10)


# -------------------------------------------------------------------- mixture
def test_mixture_fraction_recovers_known_mix():
    real = np.array([0.0, 0.1, 0.8, 0.1, 0.0]) + 1e-6
    error = np.array([0.6, 0.3, 0.1, 0.0, 0.0]) + 1e-6
    test = 10_000 * (0.3 * error + 0.7 * real)
    assert mixture_fraction(test, real / real.sum(), error / error.sum()) == pytest.approx(0.3, abs=0.01)


def test_mixture_fraction_of_pure_real_is_near_zero():
    real = np.array([0.0, 0.1, 0.8, 0.1, 0.0]) + 1e-6
    error = np.array([0.6, 0.3, 0.1, 0.0, 0.0]) + 1e-6
    assert mixture_fraction(1000 * real, real / real.sum(), error / error.sum()) < 0.01


def test_default_error_shape_is_a_low_skewed_distribution():
    shape = default_error_shape(20)
    assert shape.sum() == pytest.approx(1.0)
    assert shape[:10].sum() > 0.9


# ------------------------------------------------------------------ intervals
def test_wilson_interval_contains_proportion():
    p, low, high = wilson(45, 50)
    assert p == 0.9 and low < 0.9 < high and 0 <= low and high <= 1


def test_wilson_handles_zero_total():
    assert np.isnan(wilson(0, 0)[0])


def test_mean_interval_single_value():
    assert mean_interval(np.array([3.0])) == (3.0, 3.0, 3.0)














# ------------------------------------------------------------------- controls
@pytest.mark.parametrize(
    "observed, present, genotype, expected",
    [
        (None, False, "0/1", "sample absent"),
        (None, True, "0/1", "site absent"),
        ((0, 30, 0), True, "0/1", "called reference"),
        ((-1, 0, 0), True, "0/1", "no-call"),
        ((1, 15, 14), True, "0/1", "detected"),
        ((2, 0, 30), True, "0/1", "detected, genotype differs"),
        ((1, 15, 14), True, "", "detected"),
    ],
)
def test_classify_control(observed, present, genotype, expected):
    assert classify({"genotype": genotype}, observed, present) == expected
