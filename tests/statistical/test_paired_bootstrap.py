"""Statistical test: paired comparison intervals on correlated callsets.

Several independent cohorts are simulated; each is "called" twice from the
same true genotypes with different error rates, so the two callsets are
correlated as two calling modes of the same samples are. The paired
bootstrap should be narrower than intervals that ignore the pairing, and
still cover the true score difference about as often as a 95% interval
should. Marked ``slow``; the fuller calibration table comes from
``benchmarks/validate_comparison.py``.
"""

from __future__ import annotations

import json

import numpy as np
import pytest

import vcq
from vcq.config import BUILDS, RunConfig
from vcq.expectations.empirical import build_bundle
from vcq.scoring.compare import bootstrap, interval
from vcq.simulate import simulate

pytestmark = pytest.mark.slow

MODES = {"a": {"fp_per_mb": 8.0, "fn": 0.05}, "b": {"fp_per_mb": 16.0, "fn": 0.08}}
SEEDS = range(31, 36)
REPLICATES = 100


@pytest.fixture(scope="module")
def cohorts(tmp_path_factory):
    rows = []
    for seed in SEEDS:
        out = tmp_path_factory.mktemp(f"pair{seed}")
        manifest = simulate(
            str(out),
            n_unrelated=50,
            n_families=12,
            n_panel=150,
            n_autosomes=3,
            chrom_length=1_500_000,
            seed=seed,
            modes=MODES,
            anomalies=False,
        )
        bundle = str(out / "bundle.json")
        build_bundle(manifest["panel"], RunConfig(genome=BUILDS["sim"])).save(bundle)
        comparison = vcq.compare(
            {k: manifest["modes"][k]["vcf"] for k in MODES},
            build="sim",
            pedigree=manifest["ped"],
            controls=manifest["controls"],
            bundle=bundle,
            window=250_000,
            replicates=REPLICATES,
            seed=seed,
        )
        truth = {k: json.load(open(manifest["modes"][k]["truth"]))["score"] for k in MODES}
        a, b = comparison["a"], comparison["b"]
        paired = comparison.difference("a", "b")
        independent = bootstrap(a._extra["bootstrap"], b._extra["bootstrap"], REPLICATES, seed, paired=False)
        rows.append(
            {
                "truth": truth["a"] - truth["b"],
                "paired": paired,
                "independent": interval(independent.score),
                "formula_width": ((a.score.high - a.score.low) ** 2 + (b.score.high - b.score.low) ** 2) ** 0.5,
            }
        )
    return rows


def test_every_comparison_is_paired(cohorts):
    assert all(r["paired"]["method"] == "paired_bootstrap" for r in cohorts)


def test_paired_intervals_are_narrower_than_unpaired(cohorts):
    paired = np.array([r["paired"]["high"] - r["paired"]["low"] for r in cohorts])
    independent = np.array([r["independent"][1] - r["independent"][0] for r in cohorts])
    formula = np.array([r["formula_width"] for r in cohorts])
    assert paired.mean() < independent.mean(), (paired, independent)
    assert paired.mean() < formula.mean(), (paired, formula)


def test_paired_intervals_cover_the_true_difference(cohorts):
    """At 95%, missing more than one of five would happen about 2% of the time."""
    covered = [r["paired"]["low"] <= r["truth"] <= r["paired"]["high"] for r in cohorts]
    assert sum(covered) >= len(cohorts) - 1, [(r["truth"], r["paired"]["low"], r["paired"]["high"]) for r in cohorts]
