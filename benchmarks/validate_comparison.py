"""Calibration of comparison intervals on simulated pairs of callsets.

Usage::

    python benchmarks/validate_comparison.py [out_dir] [n_cohorts] [first_seed]

Simulates ``n_cohorts`` independent cohorts. Each cohort is "called" twice
from the same true genotypes, with different error rates, so the two
callsets share samples, genome, trios, and controls: correlated, as two
calling modes are. For every cohort the score difference is estimated with
an interval in four ways, and the script prints a Markdown table of how often
each interval covers the true difference and how wide it is on average:

* the paired bootstrap over samples and blocks together (what
  ``vcq compare`` reports),
* the paired bootstrap over genomic blocks only,
* an independent (unpaired) bootstrap over blocks, which ignores pairing,
* the old unpaired formula, from the two score intervals.
"""

from __future__ import annotations

import json
import sys

import numpy as np

import vcq
from vcq.config import BUILDS, RunConfig
from vcq.expectations.empirical import build_bundle
from vcq.scoring.compare import bootstrap, interval
from vcq.simulate import simulate

MODES = {"a": {"fp_per_mb": 8.0, "fn": 0.05}, "b": {"fp_per_mb": 16.0, "fn": 0.08}}
METHODS = ("paired, samples and blocks", "paired, blocks", "independent, blocks", "unpaired formula")


def one_cohort(out_dir: str, seed: int, replicates: int = 200) -> dict:
    """Intervals on ``a - b`` for each method, and the true difference."""
    manifest = simulate(
        out_dir,
        n_unrelated=60,
        n_families=15,
        n_panel=200,
        n_autosomes=3,
        chrom_length=2_000_000,
        seed=seed,
        modes=MODES,
        anomalies=False,
    )
    bundle = f"{out_dir}/bundle.json"
    build_bundle(manifest["panel"], RunConfig(genome=BUILDS["sim"])).save(bundle)
    comparison = vcq.compare(
        {k: manifest["modes"][k]["vcf"] for k in MODES},
        build="sim",
        pedigree=manifest["ped"],
        controls=manifest["controls"],
        bundle=bundle,
        window=250_000,
        replicates=replicates,
        seed=seed,
    )
    truth = {k: json.load(open(manifest["modes"][k]["truth"]))["score"] for k in MODES}
    a, b = comparison["a"], comparison["b"]
    ia, ib = a._extra["bootstrap"], b._extra["bootstrap"]
    estimate = a.score.value - b.score.value
    half = ((a.score.high - a.score.low) ** 2 + (b.score.high - b.score.low) ** 2) ** 0.5 / 2
    return {
        "truth": truth["a"] - truth["b"],
        "estimate": estimate,
        "paired, blocks": interval(bootstrap(ia, ib, replicates, seed, units="blocks").score),
        "paired, samples and blocks": interval(bootstrap(ia, ib, replicates, seed, units="both").score),
        "independent, blocks": interval(bootstrap(ia, ib, replicates, seed, paired=False, units="blocks").score),
        "unpaired formula": (estimate - half, estimate + half),
    }


def main(out_dir: str = "data/comparison", n_cohorts: int = 20, first_seed: int = 100) -> None:
    rows = []
    for seed in range(first_seed, first_seed + n_cohorts):
        rows.append(one_cohort(f"{out_dir}/cohort{seed}", seed))
        print(f"cohort {seed}: {json.dumps(rows[-1])}", file=sys.stderr, flush=True)
    error = np.array([r["estimate"] - r["truth"] for r in rows])
    print(
        f"{len(rows)} cohorts. Estimated minus true score difference: "
        f"mean {error.mean():+.2f}, SD {error.std(ddof=1):.2f} points.\n"
    )
    print("| Interval | Covers the true difference | Mean width (score points) |")
    print("| --- | --- | --- |")
    for method in METHODS:
        cover = sum(r[method][0] <= r["truth"] <= r[method][1] for r in rows)
        width = np.mean([r[method][1] - r[method][0] for r in rows])
        print(f"| {method} | {cover} of {len(rows)} | {width:.2f} |")


if __name__ == "__main__":
    main(*(sys.argv[1:2] or ["data/comparison"]), *(int(a) for a in sys.argv[2:4]))
