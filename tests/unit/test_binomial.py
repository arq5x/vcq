"""Fast binomial probabilities and the thinned miss grid (vcq.stats.binomial)."""

import numpy as np
import pytest
from scipy.stats import binom

from vcq.config import SIMULATED
from vcq.estimators.spectrum import MISS_GRID, expected_grid
from vcq.expectations.gnomad import build_provider
from vcq.scan.territory import Territory
from vcq.stats.binomial import THIN_BLOCK, binom_pmf, thin


@pytest.mark.parametrize("n", [1, 7, 300, 4000])
def test_binom_pmf_matches_scipy(n):
    k = np.arange(n + 1)[None, :]
    p = np.array([0.0, 1e-7, 1e-3, 0.3, 0.999, 1.0])[:, None]
    np.testing.assert_allclose(binom_pmf(k, n, p), binom.pmf(k, n, p), rtol=1e-9, atol=1e-300)


@pytest.mark.parametrize("miss", [0.0, 0.005, 0.25, 0.5, 1.0])
def test_thin_matches_the_binomial_matrix(miss):
    n = THIN_BLOCK + 37  # more than one block
    spectrum = np.random.default_rng(0).random(n + 1)
    k = np.arange(n + 1)
    expected = binom.pmf(k[:, None], k[None, :], 1.0 - miss) @ spectrum
    got = thin(spectrum, miss)
    np.testing.assert_allclose(got, expected, rtol=1e-9, atol=1e-12)
    assert got.sum() == pytest.approx(spectrum.sum(), rel=1e-12)  # lost sites move to 0 carriers


def _provider():
    rng = np.random.default_rng(3)
    sites = []
    for _ in range(3000):
        site = {}
        for g, people in (("afr", 4000), ("nfe", 6000)):
            p = min(0.9, 10 ** rng.uniform(-4, 0))
            geno = rng.multinomial(people, [(1 - p) ** 2, 2 * p * (1 - p), p * p])
            site[g] = (int(geno[1] + 2 * geno[2]), 2 * people, int(geno[2]))
        sites.append(site)
    territory = Territory.from_regions([("chr1", 1, 1_000_000)], SIMULATED)
    return build_provider(sites, {"afr": 0.3, "nfe": 0.7}, territory=territory)


def test_the_thinned_grid_equals_one_provider_call_per_miss_rate():
    """Thinning commutes with subsampling and with summing groups, so the grid is exact."""
    exp, n = _provider(), 120
    grid = expected_grid(exp, n)
    assert grid.shape == (len(MISS_GRID), n + 1)
    for i in (0, 1, 40, 100):
        direct = exp.carrier_spectrum(n, float(MISS_GRID[i]))
        np.testing.assert_allclose(grid[i], direct, rtol=1e-9, atol=1e-12 * direct.max())
