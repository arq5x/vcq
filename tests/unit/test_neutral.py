from itertools import combinations

import numpy as np
import pytest

from vcq.stats.neutral import (
    carriers_given_alleles,
    neutral_carrier_spectrum,
    private_sites,
    scale_to_shared,
    segregating_sites,
)


def brute_force(n: int) -> np.ndarray:
    """theta / j allele spectrum, mapped to carriers by enumerating every placement of j alleles."""
    out = np.zeros(n + 1)
    for j in range(1, 2 * n):
        placements = list(combinations(range(2 * n), j))
        for chosen in placements:
            carriers = len({c // 2 for c in chosen})  # chromosomes 2i, 2i+1 belong to person i
            out[carriers] += 1.0 / j / len(placements)
    return out


@pytest.mark.parametrize("n", [1, 2, 3, 4, 5])
def test_matches_enumeration(n):
    np.testing.assert_allclose(neutral_carrier_spectrum(n), brute_force(n), rtol=1e-12)


@pytest.mark.parametrize("n", [10, 200, 2500])
def test_total_is_watterson_constant(n):
    a = (1.0 / np.arange(1, 2 * n)).sum()
    assert neutral_carrier_spectrum(n).sum() == pytest.approx(a, rel=1e-10)


def test_carrier_distribution_sums_to_one_over_c():
    n, j = 30, 17
    total = sum(carriers_given_alleles(n, c)[j - c] for c in range((j + 1) // 2, j + 1))
    assert total == pytest.approx(1.0)


def test_rare_classes_fall_roughly_as_one_over_k():
    s = neutral_carrier_spectrum(1000)
    # Rare variants are almost all heterozygous, so k carriers ~ k alleles.
    assert s[1] / s[2] == pytest.approx(2.0, rel=0.01)
    assert s[1] / s[10] == pytest.approx(10.0, rel=0.02)


def test_theta_ignores_singletons():
    neutral = neutral_carrier_spectrum(50)
    observed = 3.0 * neutral
    observed[1] += 1000.0  # false-positive singletons
    np.testing.assert_allclose(scale_to_shared(neutral, observed), 3.0 * neutral)


@pytest.mark.parametrize("n", [1, 2, 7, 300])
def test_closed_forms_match_the_spectrum(n):
    s = neutral_carrier_spectrum(n)
    assert segregating_sites(n) == pytest.approx(s.sum())
    assert private_sites(n) == pytest.approx(s[1])


def test_subsampled_neutral_spectrum_is_neutral():
    # One theta serves every subsample size: projecting people keeps the shape.
    # Classes 0 and n differ: sites lost from, or fixed in, the subsample.
    from vcq.expectations.empirical import subsample_pmf

    big, small = 60, 15
    projected = subsample_pmf(big, small) @ neutral_carrier_spectrum(big)
    np.testing.assert_allclose(projected[1:small], neutral_carrier_spectrum(small)[1:small], rtol=1e-9)
