"""Heterogeneity statistics checked against values worked by hand."""

from __future__ import annotations

import json
import math

import numpy as np
import pytest

from vcq.estimators.base import Dependence, Estimate, Quantity
from vcq.scoring import pool, score
from vcq.scoring.fit import agreement, assess, heterogeneity

ONES = np.ones(3)


def test_values_within_their_intervals_show_no_heterogeneity():
    # Fixed mean 2; Q = 1 + 0 + 1 = 2 on 2 df, so tau^2 = 0, I^2 = 0, p = exp(-1).
    h = heterogeneity("x", ["a", "b", "c"], np.array([1.0, 2.0, 3.0]), ONES)
    assert h.q == pytest.approx(2.0) and h.df == 2
    assert h.p == pytest.approx(math.exp(-1))
    assert h.i2 == 0.0 and h.tau2 == 0.0 and not h.flagged
    assert [i.residual for i in h.influence] == pytest.approx([-1.0, 0.0, 1.0])
    assert [i.weight for i in h.influence] == pytest.approx([1 / 3] * 3)


def test_one_far_estimate_is_heterogeneity_and_is_named():
    # Fixed mean 2; Q = 4 + 4 + 16 = 24 on 2 df; C = 3 - 3/3 = 2;
    # tau^2 = (24 - 2) / 2 = 11; I^2 = 22/24; p = exp(-12).
    h = heterogeneity("x", ["a", "b", "c"], np.array([0.0, 0.0, 6.0]), ONES)
    assert h.q == pytest.approx(24.0)
    assert h.tau2 == pytest.approx(11.0) and h.tau == pytest.approx(math.sqrt(11))
    assert h.i2 == pytest.approx(22 / 24)
    assert h.p == pytest.approx(math.exp(-12))
    assert h.flagged
    # Equal standard errors give equal weights, so the pooled mean is 2.
    assert [i.residual for i in h.influence] == pytest.approx([-2 / math.sqrt(12)] * 2 + [4 / math.sqrt(12)])
    a, _, c = h.influence
    # Without c: [0, 0] agree exactly, mean 0 with variance 1/2, so
    # c's external residual is 6 / sqrt(1 + 0 + 1/2).
    assert c.loo_value == pytest.approx(0.0) and c.loo_i2 == 0.0
    assert c.loo_residual == pytest.approx(6 / math.sqrt(1.5))
    # Without a: [0, 6] give Q = 18 on 1 df, C = 1, tau^2 = 17, mean 3,
    # variance 1 / (2/18) = 9, so a's residual is -3 / sqrt(1 + 17 + 9).
    assert a.loo_value == pytest.approx(3.0) and a.loo_i2 == pytest.approx(17 / 18)
    assert a.loo_residual == pytest.approx(-3 / math.sqrt(27))
    # Bonferroni threshold for k = 3 is about 2.39: only c is an outlier.
    assert [i.outlier for i in h.influence] == [False, False, True]


def test_two_estimators_compare_directly():
    # With one left out, the other stands alone: residual is the difference
    # over the root sum of variances, (5 - 1) / sqrt(1 + 4).
    h = heterogeneity("x", ["a", "b"], np.array([1.0, 5.0]), np.array([1.0, 2.0]))
    assert h.df == 1
    assert h.influence[1].loo_residual == pytest.approx(4 / math.sqrt(5))
    assert h.influence[1].loo_value == pytest.approx(1.0)


def test_single_estimator_has_no_test():
    h = heterogeneity("x", ["a"], np.array([3.0]), np.array([1.0]))
    assert h.df == 0 and h.p is None and h.q == 0.0 and h.i2 == 0.0 and not h.flagged
    assert h.influence[0].loo_residual is None and h.influence[0].weight == 1.0


def test_agreement_sums_q_over_quantities():
    low = heterogeneity("fp_per_mb", list("abc"), np.array([1.0, 2.0, 3.0]), ONES)
    high = heterogeneity("sensitivity", list("abc"), np.array([0.0, 0.0, 6.0]), ONES)
    a = agreement([low, high])
    # Q = 2 + 24 = 26 on 4 df; I^2 = 22/26; index = 100 * 4/26.
    assert a.q == pytest.approx(26.0) and a.df == 4
    assert a.index == pytest.approx(400 / 26)
    assert a.flagged == ("sensitivity",)
    assert agreement([]).index is None


def _e(name, quantity, value, low, high):
    return Estimate(name, quantity, value, low, high, 100, Dependence.NONE, "n")


def test_tau_matches_pooling_and_output_is_json_ready():
    fp = [
        _e("a", Quantity.FP_PER_MB, 1.0, 0.8, 1.2),
        _e("b", Quantity.FP_PER_MB, 2.0, 1.7, 2.3),
        _e("c", Quantity.FP_PER_MB, 1.2, 0.9, 1.5),
    ]
    out = assess(fp)
    assert out["heterogeneity"]["sensitivity"] is None
    assert out["heterogeneity"]["fp_per_mb"]["tau"] == pytest.approx(pool(fp).tau)
    json.dumps(out, allow_nan=False)


def test_pooling_uses_the_same_fit():
    # Intervals of +-1.96 give se = 1, so this is the [0, 0, 6] case above:
    # tau^2 = 11, equal weights, mean 2, variance 12 / 3 = 4.
    es = [_e(n, Quantity.FP_PER_MB, v, v - 1.96, v + 1.96) for n, v in zip("abc", (0.0, 0.0, 6.0))]
    p = pool(es)
    assert p.value == pytest.approx(2.0) and p.tau == pytest.approx(math.sqrt(11))
    assert (p.low, p.high) == pytest.approx((2 - 1.96 * 2, 2 + 1.96 * 2))


def test_fit_does_not_change_the_grade():
    # Disagreement is reported beside the score, not folded into the grade
    # (docs/decisions/0007-estimator-agreement.md).
    fp = [_e(n, Quantity.FP_PER_MB, v, v - 0.1, v + 0.1) for n, v in zip("htf", (1.0, 1.02, 3.0))]
    sens = [_e(n, Quantity.SENSITIVITY, 0.95, 0.9, 0.99) for n in ("tr", "co")]
    assert assess(fp + sens)["agreement"]["flagged"] == ["fp_per_mb"]
    assert score(fp + sens, calls_per_mb=20.0)[0].grade == "A"
