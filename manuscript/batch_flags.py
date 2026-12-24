"""Experiment 2, the injected batches: which group tests found them, and at what size.

    python manuscript/batch_flags.py DATA_DIR

Reads ``DATA_DIR/runs/batch-*`` (``batch_effects.sh``). For every callset it
prints the test expected to find the error, the smallest p-value of any test,
and every significant test of the ``batch`` grouping; then, for the unaltered
cohort, how often 50 random halves differ.
"""

from __future__ import annotations

import json
import os
import sys

import numpy as np

from vcq.stats.group_tests import bh

EXPECTED = {"oxidation": "singletons:C>A", "ref": "het_hom_ratio", "mis": "missing",
            "bias": "mean_het_allele_fraction"}
DOSES = {"oxidation": (0.1, 0.3, 1, 3), "ref": (0.005, 0.01, 0.02, 0.05), "mis": (0.005, 0.01, 0.02, 0.05),
         "bias": (0.01, 0.03, 0.05, 0.1)}


def grouping(report: dict, name: str) -> dict:
    return next(c for c in report["groups"]["columns"] if c["name"] == name)


def altered(test: dict, group: str = "altered") -> dict:
    return next(g for g in test["groups"] if g["group"] == group)


def main(data: str) -> None:
    def load(name: str) -> dict:
        return json.load(open(os.path.join(data, "runs", f"batch-{name}", "report.json")))

    control = load("none")
    base = {t["metric"]: t for t in grouping(control, "batch")["tests"]}
    print("same split, nothing injected:", [(t["metric"], round(t["q"], 3)) for t in base.values() if t["significant"]],
          "smallest p", min((t["p"], t["metric"]) for t in base.values()))
    for kind, doses in DOSES.items():
        metric = EXPECTED[kind]
        b = altered(base[metric])
        print(f"\n{kind}: {metric}; before injection altered {b['value']:.4f}, rest {b['rest']:.4f}, "
              f"p {base[metric]['p']:.2g}")
        for dose in doses:
            tests = grouping(load(f"{kind}-{dose:g}"), "batch")["tests"]
            by = {t["metric"]: t for t in tests}
            t, g = by[metric], altered(by[metric])
            hits = [f"{x['metric']} (q {x['q']:.1g})" for x in tests if x["significant"]]
            error = by.get("transmission")
            print(f"  {dose:<6g} altered {g['value']:.4f} rest {g['rest']:.4f}  p {t['p']:.2g} q {t['q']:.2g} "
                  f"{'FOUND' if t['significant'] else 'missed'}; smallest p: {tests[0]['metric']}; "
                  f"transmission error {altered(error)['value']:.3f} against {altered(error)['rest']:.3f} "
                  f"q {error['q']:.2g}\n         significant: {', '.join(hits) or 'none'}")

    splits = [c for c in control["groups"]["columns"] if c["name"].startswith("split")]
    p = np.array([t["p"] for c in splits for t in c["tests"]])
    any_hit = sum(any(t["significant"] for t in c["tests"]) for c in splits)
    print(f"\n{len(splits)} random halves, {len(p)} tests: {any_hit} halves with any q < 0.05; "
          f"p < 0.05 in {(p < 0.05).mean():.1%}, p < 0.01 in {(p < 0.01).mean():.1%}")
    metrics = sorted({t["metric"] for c in splits for t in c["tests"]})
    rates = []
    for metric in metrics:
        x = np.array([t["p"] for c in splits for t in c["tests"] if t["metric"] == metric])
        rates.append(((x < 0.05).mean(), metric))
    print("  share of p < 0.05 by metric, highest:", [(m, round(float(r), 2)) for r, m in sorted(rates)[::-1][:6]])
    print("  hits:", [(t["metric"], round(t["q"], 3)) for c in splits for t in c["tests"] if t["significant"]])
    # The adjustment itself, on uniform p-values, for comparison with the count above.
    rng = np.random.default_rng(0)
    n = len(splits[0]["tests"])
    chance = np.mean([min(bh(list(rng.random(n)))) < 0.05 for _ in range(2000)])
    print(f"  independent uniform p-values would give any hit in {chance:.1%}")


if __name__ == "__main__":
    main(*sys.argv[1:])
