"""Singletons are compared with variants of their own type (decision 0039)."""

from __future__ import annotations

import numpy as np
import pytest

from vcq.estimators.sharing import rates
from vcq.estimators.transmission import error_share

# snv, indel, shared position: recall falls and singletons are mostly SNVs.
RECALL = np.array([1.0, 0.9, 0.8])
COMMON = np.array([7000.0, 600.0, 2400.0])
SINGLES = np.array([900.0, 40.0, 60.0])


@pytest.mark.parametrize("phi", [0.0, 0.05, 0.3])
def test_transmission_recovers_the_false_share_whatever_the_mix(phi):
    sent = 0.5 * RECALL
    totals = np.stack([SINGLES, SINGLES * sent * (1 - phi), COMMON, COMMON * sent], axis=1)
    assert error_share(totals) == pytest.approx(phi)
    pooled = 1 - (totals[:, 1].sum() / SINGLES.sum()) / (totals[:, 3].sum() / COMMON.sum())
    assert pooled < phi - 0.02  # what the pooled baseline read


def test_transmission_uses_the_pooled_baseline_for_a_thin_type():
    totals = np.array([[900.0, 450, 9000, 4500], [100.0, 45, 10, 0], [0.0, 0, 0, 0]])
    pooled = 4500 / 9010
    assert error_share(totals) == pytest.approx(1 - 495 / (1000 * pooled * 0.1 + 900 * 0.5))


def test_transmission_without_a_baseline_is_undefined():
    assert np.isnan(error_share(np.zeros((3, 4))))


@pytest.mark.parametrize("phi", [0.0, 0.05, 0.3])
def test_sharing_recovers_the_false_share_whatever_the_mix(phi):
    r, k0, k1 = np.array([0.5]), np.array([0.0]), np.array([1.0])
    rare_inf, private_inf = (np.stack([x, x])[None] for x in (COMMON, SINGLES))
    p = 0.05
    alt, alt_sq = rare_inf * 10, rare_inf * 100  # 10 of 200 alleles
    rare_shared = rare_inf * (0.5 * RECALL + p / 2)
    private_shared = private_inf * 0.5 * RECALL * (1 - phi)
    recall, got, by_type = rates(private_inf, private_shared, rare_inf, rare_shared, alt, alt_sq, r, k0, k1,
                                 np.array([[100, 100]]))
    assert got == pytest.approx(phi)
    assert by_type == pytest.approx(RECALL)
    assert recall == pytest.approx((RECALL * COMMON).sum() / COMMON.sum())
