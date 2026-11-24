"""Estimator agreement on simulated data: quiet when estimators agree, loud when one is biased."""

from __future__ import annotations

from dataclasses import replace

import pytest

import vcq
from vcq.scoring.fit import assess


@pytest.fixture(scope="module")
def result(tiny, tiny_kwargs):
    mode = tiny["modes"]["balanced"]
    return vcq.run(mode["vcf"], truth=mode["truth"], **tiny_kwargs)


def biased(estimates, name, factor):
    """``estimates`` with one false-positive estimator scaled by ``factor``, interval and all."""
    return [
        replace(e, value=e.value * factor, low=e.low * factor, high=e.high * factor)
        if e.estimator == name and e.quantity is vcq.Quantity.FP_PER_MB
        else e
        for e in estimates
    ]


def test_fit_is_in_the_result_and_json(result):
    saved = result.to_dict()["fit"]
    assert set(saved["heterogeneity"]) == {"fp_per_mb", "sensitivity"}
    fp = saved["heterogeneity"]["fp_per_mb"]
    every = [e for e in result.estimates if e.quantity is vcq.Quantity.FP_PER_MB]
    # Agreement counts every estimator; pooling skips the unpooled checks (decision 0013).
    assert fp["k"] == len(every)
    assert result.pooled["fp_per_mb"]["k"] == len([e for e in every if e.pooled]) < len(every)
    pooled_only = assess([e for e in result.estimates if e.pooled])["heterogeneity"]["fp_per_mb"]
    assert result.pooled["fp_per_mb"]["tau"] == pytest.approx(pooled_only["tau"])
    assert "agreement" in result.summary()


def test_agreeing_estimators_are_not_flagged(result):
    agreement = result.fit["agreement"]
    assert agreement["flagged"] == []
    assert agreement["p"] > 0.05
    for h in result.fit["heterogeneity"].values():
        assert not any(i["outlier"] for i in h["influence"])


@pytest.mark.parametrize("name", ["hemizygous", "allele_fraction", "titv"])
def test_a_biased_estimator_is_flagged_and_named(result, name):
    fit = assess(biased(result.estimates, name, 3.0))
    fp = fit["heterogeneity"]["fp_per_mb"]
    assert fp["flagged"] and fit["agreement"]["flagged"] == ["fp_per_mb"]
    worst = max(fp["influence"], key=lambda i: abs(i["loo_residual"]))
    assert worst["estimator"] == name and worst["outlier"]
    # Leaving the biased estimator out removes most of the disagreement.
    assert worst["loo_i2"] < fp["i2"]
    assert fit["agreement"]["index"] < result.fit["agreement"]["index"]
