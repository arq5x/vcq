"""Statistical tests: do the estimators recover known error rates on an exome?

Mirrors ``test_recovery.py`` with ``--assay exome``: errors are placed on
and around the capture targets, rates are per Mb of target territory, and
the tolerances are the genome ones. Marked ``slow``: ``pytest -m slow``.
"""

from __future__ import annotations

import pytest

import vcq
from vcq.config import BUILDS, SIMULATED, RunConfig
from vcq.expectations.empirical import build_bundle
from vcq.scan.territory import Territory
from vcq.simulate import EXOME_CHROM_LENGTH, simulate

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
    out = tmp_path_factory.mktemp("exome_recovery")
    manifest = simulate(str(out), n_unrelated=60, n_families=15, n_panel=200, n_autosomes=3,
                        chrom_length=EXOME_CHROM_LENGTH, seed=11, modes=MODES, anomalies=False,
                        assay="exome")
    bundle = str(out / "bundle.json")
    territory = Territory.from_bed(manifest["targets"], manifest["padding"], SIMULATED)
    build_bundle(manifest["panel"], RunConfig(genome=BUILDS["sim"]), territory).save(bundle)
    return {
        label: vcq.run(info["vcf"], build="sim", pedigree=manifest["ped"], controls=manifest["controls"],
                       bundle=bundle, truth=info["truth"], window=250_000,
                       assay="exome", targets=manifest["targets"], padding=manifest["padding"])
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


CONTROLS_LOSSY_REASON = (
    "observed controls recall 1.000 (3 of 3 on-target controls) vs truth 0.852: the simulator draws "
    "200 controls genome-wide and only 3 land on the exome targets, so recall over them is noise"
)


def with_xfail(label, estimator, *rest):
    marks = []
    if label == "lossy" and estimator == "controls":
        marks = [pytest.mark.xfail(strict=True, reason=CONTROLS_LOSSY_REASON)]
    return pytest.param(label, estimator, *rest, marks=marks)


@pytest.mark.parametrize(
    ("label", "estimator"),
    [with_xfail(label, estimator)
     for label in ["clean", "balanced", "lossy"]
     for estimator in ["controls", "transmission", "rarefaction", "spectrum", "sharing"]],
)
def test_sensitivity_recovery(runs, label, estimator):
    """Recovery: sensitivity within 0.07 of the truth."""
    result = runs[label]
    estimate = by_name(result, "sensitivity")[estimator]
    assert abs(estimate.value - result.truth["sensitivity"]) < 0.07, (estimate.value, result.truth["sensitivity"])


@pytest.mark.parametrize(
    "label",
    ["clean", "balanced", pytest.param("lossy", marks=pytest.mark.xfail(strict=True, reason=CONTROLS_LOSSY_REASON))],
)
def test_controls_outside_counted(runs, label):
    """Controls off the targets are counted, and recall over the rest tracks the truth."""
    result = runs[label]
    controls = by_name(result, "sensitivity")["controls"]
    assert controls.details["n_outside_targets"] > 0
    assert abs(controls.value - result.truth["sensitivity"]) < 0.05, (controls.value, result.truth["sensitivity"])
