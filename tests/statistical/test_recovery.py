"""Statistical tests: do the estimators recover known error rates?

These simulate a mid-sized cohort, so they are marked ``slow`` and belong
in the nightly run: ``pytest -m slow``. Tolerances are deliberately loose;
they catch a broken estimator, not a 5% drift. Tight tracking belongs in
``benchmarks/validate_simulation.py``.
"""

from __future__ import annotations

from dataclasses import replace

import pytest

import vcq
from vcq.config import BUILDS, RunConfig
from vcq.expectations.empirical import build_bundle
from vcq.scoring.fit import assess
from vcq.simulate import simulate

pytestmark = pytest.mark.slow

FP_ESTIMATORS = ["hemizygous", "allele_fraction", "titv", "rarefaction", "spectrum", "sharing", "transmission"]

MODES = {
    "clean": {"fp_per_mb": 0.0, "fn": 0.0},
    "balanced": {"fp_per_mb": 8.0, "fn": 0.05},
    "noisy": {"fp_per_mb": 60.0, "fn": 0.02},
    "lossy": {"fp_per_mb": 2.0, "fn": 0.20},
}


@pytest.fixture(scope="module")
def runs(tmp_path_factory):
    out = tmp_path_factory.mktemp("recovery")
    manifest = simulate(str(out), n_unrelated=60, n_families=15, n_panel=200, n_autosomes=3,
                        chrom_length=2_000_000, seed=11, modes=MODES, anomalies=False)
    bundle = str(out / "bundle.json")
    build_bundle(manifest["panel"], RunConfig(genome=BUILDS["sim"])).save(bundle)
    return {
        label: vcq.run(info["vcf"], build="sim", pedigree=manifest["ped"], controls=manifest["controls"],
                       bundle=bundle, truth=info["truth"], window=250_000)
        for label, info in manifest["modes"].items()
    }


def by_name(result, quantity):
    return {e.estimator: e for e in result.estimates if e.quantity.value == quantity}


@pytest.mark.parametrize("label", ["balanced", "noisy"])
@pytest.mark.parametrize("estimator", FP_ESTIMATORS)
def test_false_positive_recovery(runs, label, estimator):
    """Recovery: each estimator lands within a factor of 1.5 of the truth."""
    result = runs[label]
    estimate = by_name(result, "fp_per_mb")[estimator]
    truth = result.truth["fp_per_mb"]
    assert truth / 1.5 < estimate.value < truth * 1.5, (estimate.value, truth)


@pytest.mark.parametrize("estimator", FP_ESTIMATORS)
def test_null_no_errors_means_near_zero(runs, estimator):
    """Null: on error-free calls, false positives are estimated near zero."""
    estimate = by_name(runs["clean"], "fp_per_mb")[estimator]
    assert estimate.value < 1.0, estimate.value


@pytest.mark.parametrize("label", ["clean", "balanced", "lossy"])
@pytest.mark.parametrize("estimator", ["controls", "transmission", "rarefaction", "spectrum", "sharing"])
def test_sensitivity_recovery(runs, label, estimator):
    """Recovery: sensitivity within 0.07 of the truth."""
    result = runs[label]
    estimate = by_name(result, "sensitivity")[estimator]
    assert abs(estimate.value - result.truth["sensitivity"]) < 0.07, (estimate.value, result.truth["sensitivity"])


def test_score_tracks_truth(runs):
    for label, result in runs.items():
        assert abs(result.score.value - result.truth["score"]) < 4, label


def test_score_ranks_callsets_like_the_truth(runs):
    estimated = sorted(runs, key=lambda k: runs[k].score.value)
    true = sorted(runs, key=lambda k: runs[k].truth["score"])
    assert estimated == true


@pytest.mark.parametrize("label", ["clean", "balanced", "lossy"])
def test_agreeing_estimators_fit(runs, label):
    """Fit: where every estimator is close to the truth, no quantity is flagged."""
    agreement = runs[label].fit["agreement"]
    assert agreement["flagged"] == [] and agreement["p"] > 0.05, agreement


@pytest.mark.parametrize("estimator", ["hemizygous", "allele_fraction", "titv", "transmission"])
def test_a_biased_estimator_is_flagged(runs, estimator):
    """Fit: doubling one false-positive estimate is flagged and traced to that estimator."""
    doubled = [
        replace(e, value=2 * e.value, low=2 * e.low, high=2 * e.high)
        if e.estimator == estimator and e.quantity.value == "fp_per_mb"
        else e
        for e in runs["balanced"].estimates
    ]
    fp = assess(doubled)["heterogeneity"]["fp_per_mb"]
    worst = max(fp["influence"], key=lambda i: abs(i["loo_residual"]))
    assert fp["flagged"] and worst["estimator"] == estimator and worst["outlier"], fp
