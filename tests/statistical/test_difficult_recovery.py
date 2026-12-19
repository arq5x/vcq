"""Statistical tests: errors planted in difficult regions stay out of the main estimates.

The simulator plants ``difficult_errors`` extra false calls per sample per Mb
in one window per autosome and lists the windows in ``difficult.bed``; the
truth's ``fp_per_mb`` counts errors outside those windows per main Mb. A run
that sets the windows aside (``--difficult difficult.bed``) recovers that
truth within the tolerance ``test_recovery.py`` uses (a factor of 1.5); a
run that keeps them (``--no-difficult``) overshoots it by far more, and the
difficult-regions panel shows the excess in the ``user`` row. Marked
``slow``: ``pytest -m slow``.
"""

from __future__ import annotations

import pytest

import vcq
from vcq.api import panel_bundle
from vcq.config import BUILDS, RunConfig
from vcq.expectations.empirical import build_bundle
from vcq.simulate import simulate

pytestmark = pytest.mark.slow

FP_ESTIMATORS = ["hemizygous", "allele_fraction", "titv", "rarefaction", "spectrum", "sharing", "transmission"]
#: The hemizygous estimator reads chrX, where no errors are planted, so only
#: the estimators that read autosomal calls see the planted excess.
AUTOSOMAL_FP_ESTIMATORS = [e for e in FP_ESTIMATORS if e != "hemizygous"]
#: Tolerance of ``test_recovery.py``: an estimate within a factor of 1.5 of the truth.
FACTOR = 1.5
DIFFICULT_ERRORS = 1000.0


@pytest.fixture(scope="module")
def runs(tmp_path_factory):
    out = tmp_path_factory.mktemp("difficult_recovery")
    manifest = simulate(
        str(out),
        n_unrelated=60,
        n_families=15,
        n_panel=200,
        n_autosomes=3,
        chrom_length=2_000_000,
        seed=11,
        modes={"balanced": {"fp_per_mb": 8.0, "fn": 0.05}},
        anomalies=False,
        difficult_errors=DIFFICULT_ERRORS,
    )
    split_bundle = str(out / "split_bundle.json")
    panel_bundle(manifest["panel"], build="sim", difficult=[manifest["difficult"]]).save(split_bundle)
    whole_bundle = str(out / "whole_bundle.json")
    build_bundle(manifest["panel"], RunConfig(genome=BUILDS["sim"])).save(whole_bundle)
    info = manifest["modes"]["balanced"]
    common = dict(
        build="sim", pedigree=manifest["ped"], controls=manifest["controls"], truth=info["truth"], window=250_000
    )
    return {
        "split": vcq.run(info["vcf"], bundle=split_bundle, difficult=[manifest["difficult"]], **common),
        "whole": vcq.run(info["vcf"], bundle=whole_bundle, split=False, **common),
        "manifest": manifest,
    }


def by_name(result, quantity):
    return {e.estimator: e for e in result.estimates if e.quantity.value == quantity}


def test_truth_is_over_the_main_territory(runs):
    """The truth divides by the same main Mb the split run uses."""
    info = runs["manifest"]["modes"]["balanced"]
    assert runs["split"].meta["territory"]["main_autosome_mb"] == pytest.approx(info["main_autosome_mb"])
    # The planted excess, spread over the whole territory, is far outside the tolerance.
    assert info["whole_fp_per_mb"] > 3 * FACTOR * info["fp_per_mb"], info


@pytest.mark.parametrize("estimator", FP_ESTIMATORS)
def test_main_estimates_ignore_errors_in_difficult_regions(runs, estimator):
    """Recovery: with the windows set aside, each estimator is within a factor of 1.5 of the truth."""
    result = runs["split"]
    estimate = by_name(result, "fp_per_mb")[estimator]
    truth = result.truth["fp_per_mb"]
    assert truth / FACTOR < estimate.value < truth * FACTOR, (estimate.value, truth)


@pytest.mark.parametrize("estimator", AUTOSOMAL_FP_ESTIMATORS)
def test_without_the_split_the_planted_errors_inflate_estimates(runs, estimator):
    """Control: with the split off, the planted errors push every autosomal estimate
    at least twice past the tolerance's upper bound, so the split test is not passing by luck."""
    result = runs["whole"]
    estimate = by_name(result, "fp_per_mb")[estimator]
    truth = result.truth["fp_per_mb"]
    assert estimate.value > 2 * FACTOR * truth, (estimate.value, truth)


def test_panel_shows_the_excess_in_the_user_row(runs):
    """The difficult-regions panel's ``user`` row reads well above the main slice."""
    rows = {row["key"]: row for row in runs["split"].difficult["rows"]}
    assert rows["main"]["ratio"] == pytest.approx(1.0)
    assert rows["user"]["reference"] == "main slice"
    assert rows["user"]["ratio"] > 1.5, rows["user"]
