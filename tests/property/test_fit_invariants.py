"""Property tests: invariants of the heterogeneity statistics."""

from __future__ import annotations

import numpy as np
import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

from vcq.scoring.fit import heterogeneity

finite = st.floats(min_value=-100, max_value=100, allow_nan=False)
positive = st.floats(min_value=0.05, max_value=20, allow_nan=False)


@st.composite
def pools(draw):
    k = draw(st.integers(min_value=2, max_value=7))
    values = np.array(draw(st.lists(finite, min_size=k, max_size=k)))
    se = np.array(draw(st.lists(positive, min_size=k, max_size=k)))
    return values, se


def _h(values, se):
    return heterogeneity("x", [f"e{i}" for i in range(len(values))], values, se)


@settings(max_examples=200, deadline=None)
@given(pools())
def test_ranges(pool):
    h = _h(*pool)
    assert h.q >= 0 and 0 <= h.i2 < 1 and h.tau2 >= 0
    assert 0 <= h.p <= 1
    assert sum(i.weight for i in h.influence) == pytest.approx(1.0)
    assert all(0 <= i.loo_i2 < 1 for i in h.influence)


@settings(max_examples=200, deadline=None)
@given(pools(), finite, st.floats(min_value=0.1, max_value=10))
def test_location_and_scale_invariance(pool, shift, scale):
    # Q, I^2, and standardized residuals are unit-free; tau carries the units.
    values, se = pool
    h = _h(values, se)
    moved = _h(scale * values + shift, scale * se)
    assert moved.q == pytest.approx(h.q, rel=1e-6, abs=1e-6)
    assert moved.i2 == pytest.approx(h.i2, abs=1e-6)
    assert moved.tau == pytest.approx(scale * h.tau, rel=1e-6, abs=1e-6)
    for a, b in zip(h.influence, moved.influence):
        assert b.residual == pytest.approx(a.residual, rel=1e-6, abs=1e-6)
        assert b.loo_residual == pytest.approx(a.loo_residual, rel=1e-6, abs=1e-6)


@settings(max_examples=200, deadline=None)
@given(pools(), st.randoms(use_true_random=False))
def test_order_does_not_matter(pool, rnd):
    values, se = pool
    order = list(range(len(values)))
    rnd.shuffle(order)
    h, p = _h(values, se), _h(values[order], se[order])
    assert p.q == pytest.approx(h.q, rel=1e-9, abs=1e-9)
    by_name = {i.estimator: i for i in h.influence}
    for j, i in zip(order, p.influence):
        assert i.loo_residual == pytest.approx(by_name[f"e{j}"].loo_residual, rel=1e-9, abs=1e-9)


@given(finite, st.lists(positive, min_size=2, max_size=7))
def test_identical_estimates_agree_perfectly(value, se):
    h = _h(np.full(len(se), value), np.array(se))
    assert h.q == pytest.approx(0.0, abs=1e-9) and h.i2 == 0.0 and not h.flagged
    assert not any(i.outlier for i in h.influence)
