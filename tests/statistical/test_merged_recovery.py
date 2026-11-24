"""Statistical tests: on merged input, do the bounds bracket the truth?

The simulated callsets are written as a merge of single-sample calls
(``vcq.simulate(merged=...)``), so non-carriers are ``./.`` or ``0/0``
without depth and vcq must detect merged input on its own. The calls, and so
the true rates, are those of the joint simulation. Marked ``slow``.
"""

from __future__ import annotations

import pytest

import vcq
from vcq.config import BUILDS, RunConfig
from vcq.expectations.empirical import build_bundle
from vcq.simulate import simulate

pytestmark = pytest.mark.slow

MODES = {
    "balanced": {"fp_per_mb": 8.0, "fn": 0.05},
    "noisy": {"fp_per_mb": 60.0, "fn": 0.02},
    "lossy": {"fp_per_mb": 2.0, "fn": 0.20},
}


@pytest.fixture(scope="module", params=["missing", "ref"])
def runs(request, tmp_path_factory):
    out = tmp_path_factory.mktemp(f"merged_{request.param}")
    # The --missing-to-ref style mainly exercises detection, so one smaller callset will do.
    if request.param == "missing":
        modes, n_autosomes = MODES, 3
    else:
        modes, n_autosomes = {"balanced": MODES["balanced"]}, 2
    manifest = simulate(
        str(out),
        n_unrelated=60,
        n_families=15,
        n_panel=200,
        n_autosomes=n_autosomes,
        chrom_length=2_000_000,
        seed=13,
        modes=modes,
        anomalies=False,
        merged=request.param,
    )
    bundle = str(out / "bundle.json")
    build_bundle(manifest["panel"], RunConfig(genome=BUILDS["sim"])).save(bundle)
    return {
        label: vcq.run(
            info["merged_vcf"],
            build="sim",
            pedigree=manifest["ped"],
            controls=manifest["controls"],
            bundle=bundle,
            truth=info["truth"],
            window=250_000,
        )
        for label, info in manifest["modes"].items()
    }


def test_merged_input_is_detected(runs):
    for label, result in runs.items():
        assert result.input["input_type"] == "merged" and result.input["source"] == "auto", label


def test_score_range_brackets_the_true_score(runs):
    for label, result in runs.items():
        s, truth = result.score, result.truth
        assert s.views is not None, label
        assert s.low <= truth["score"] <= s.high, (label, s.low, truth["score"], s.high)


def test_sensitivity_range_brackets_the_true_sensitivity(runs):
    """Sensitivity is the component the merged-input bounds widen."""
    for label, result in runs.items():
        s, truth = result.score, result.truth
        assert s.sensitivity[1] <= truth["sensitivity"] <= s.sensitivity[2], (
            label,
            s.sensitivity,
            truth["sensitivity"],
        )


def test_false_positive_rate_is_recovered(runs):
    """Same tolerance as test_recovery. Not a bracket: the pooled FP rate comes
    mostly from singleton estimators that merged input does not affect, and
    they read low when errors recur across samples (docs/ROADMAP.md), which no
    reading of ./. can fix."""
    for label, result in runs.items():
        estimate, truth = result.pooled["fp_per_mb"]["value"], result.truth["fp_per_mb"]
        assert truth / 1.5 < estimate < truth * 1.5, (label, estimate, truth)


def test_bounded_grade_is_below_a(runs):
    for label, result in runs.items():
        assert result.score.grade != "A", label
