"""A sampled run is graded below an otherwise identical full run."""

from __future__ import annotations

from vcq.estimators.base import Dependence, Estimate, Quantity
from vcq.scoring import score


def _fp(name, demo):
    return Estimate(name, Quantity.FP_PER_MB, 1.0, 0.5, 1.5, 100, demo, "n")


def _sens(name, demo):
    return Estimate(name, Quantity.SENSITIVITY, 0.95, 0.9, 0.99, 100, demo, "n")


def _grade_a_estimates():
    return [
        _fp("hemizygous", Dependence.NONE),
        _fp("titv", Dependence.LOW),
        _fp("af", Dependence.NONE),
        _sens("transmission", Dependence.NONE),
        _sens("controls", Dependence.NONE),
    ]


def test_full_run_keeps_its_grade():
    s, _ = score(_grade_a_estimates(), calls_per_mb=20.0, sampled=False)
    assert s.grade == "A" and s.sampled is False


def test_sampled_run_is_capped_below_a():
    s, _ = score(_grade_a_estimates(), calls_per_mb=20.0, sampled=True)
    assert s.sampled is True
    assert s.grade in ("B", "C") and s.grade != "A"


def test_unpooled_estimates_change_neither_score_nor_grade():
    """A check-only estimate (``spectrum``, decision 0013) is reported but not pooled."""
    from dataclasses import replace

    base = _grade_a_estimates()
    stray = [
        replace(_sens("spectrum", Dependence.HIGH), value=0.5, low=0.49, high=0.51, pooled=False),
        replace(_fp("spectrum", Dependence.HIGH), value=9.0, low=8.9, high=9.1, pooled=False),
    ]
    with_check, pooled = score(base + stray, calls_per_mb=20.0)
    alone, _ = score(base, calls_per_mb=20.0)
    assert with_check == alone and pooled["sensitivity"]["k"] == 2
    assert score(stray, calls_per_mb=20.0)[0] is None
