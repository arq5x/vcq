"""Experiment 2, exploratory: would group tests find more if ancestry were removed first?

    python manuscript/batch_by_ancestry.py DATA_DIR

For the ``batch-*`` runs, tests each per-sample metric as vcq does
(Mann-Whitney), and again after dividing by the median of the sample's
predicted ancestry group. The 50 random halves give the false-alarm rate.
"""

from __future__ import annotations

import json
import os
import sys

import numpy as np
from scipy.stats import mannwhitneyu

METRICS = ("het_hom_ratio", "nonref_per_mb")
RUNS = ("none", "ref-0.005", "ref-0.01", "ref-0.02", "ref-0.05")


def main(data: str) -> None:
    for name in RUNS:
        report = json.load(open(os.path.join(data, "runs", f"batch-{name}", "report.json")))
        ancestry = np.array([s["ancestry"] for s in report["samples"]])
        columns = {c["name"]: c["labels"] for c in report["groups"]["columns"]}
        order = [s["sample"] for s in report["samples"]]

        def labels(column: str) -> np.ndarray:
            x = columns[column]
            return np.array([x[s] for s in order] if isinstance(x, dict) else x)

        for metric in METRICS:
            raw = np.array([s[metric] for s in report["samples"]], dtype=float)
            level = {g: np.median(raw[ancestry == g]) for g in set(ancestry)}
            adjusted = raw / np.array([level[g] for g in ancestry])

            def p(values: np.ndarray, column: str) -> float:
                lab = labels(column)
                a, b = (values[lab == g] for g in sorted(set(lab) - {""}))
                return float(mannwhitneyu(a, b).pvalue)

            print(f"{name:10s} {metric:14s} p as vcq tests it {p(raw, 'batch'):.2g}, "
                  f"within ancestry {p(adjusted, 'batch'):.2g}")
            if name == "none":
                splits = [c for c in columns if c.startswith("split")]
                for title, values in (("raw", raw), ("within ancestry", adjusted)):
                    rate = np.mean([p(values, c) < 0.05 for c in splits])
                    print(f"           {len(splits)} random halves, {title}: p < 0.05 in {rate:.0%}")


if __name__ == "__main__":
    main(*sys.argv[1:])
