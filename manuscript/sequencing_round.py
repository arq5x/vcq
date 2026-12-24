"""Experiment 2, the real batch: the first 2,504 people against the 698 sequenced later.

    python manuscript/sequencing_round.py DATA_DIR [RUN]

Reads the per-sample table of a finished run (default ``v26-ALL``). Later
children are compared with the mean of their two original parents, and, in
couples with one parent from each round, the later parent with the original
one. Relatives share ancestry, so what is left is technical (or, for the
first comparison, due to generation). Wilcoxon signed-rank tests with
Benjamini-Hochberg q-values within each comparison; intervals are 95%
bootstrap intervals of the median difference over families.
"""

from __future__ import annotations

import json
import os
import sys

import numpy as np
from scipy.stats import wilcoxon

from vcq.stats.group_tests import bh

METRICS = ("nonref_per_mb", "het_hom_ratio", "titv", "missing", "mean_het_allele_fraction", "novel_per_mb")


def main(data: str, run: str = "v26-ALL") -> None:
    folder = os.path.join(data, "runs", run)
    report = json.load(open(os.path.join(folder, "report.json")))
    value = {s["sample"]: s for s in report["samples"]}
    later = {f[9] for f in (line.rstrip("\n").split("\t") for line in open(os.path.join(data, "related.index")))
             if len(f) > 9 and not f[0].startswith("#")}
    ped = [line.split() for line in open(os.path.join(folder, "samples.ped"))]
    trios = [(p[1], p[2], p[3]) for p in ped if p[2] in value and p[3] in value]
    children = [t for t in trios if t[0] in later and t[1] not in later and t[2] not in later]
    couples = {(f, m) for _, f, m in trios}
    mixed = sorted((f, m) if f in later else (m, f) for f, m in couples if (f in later) != (m in later))
    rng = np.random.default_rng(0)

    def compare(title: str, pairs: list[tuple[np.ndarray, np.ndarray]]) -> None:
        print(f"\n{title}")
        rows = []
        for metric, (a, b) in zip(METRICS, pairs):
            d = a - b
            boot = np.median(d[rng.integers(0, len(d), (2000, len(d)))], axis=1)
            rows.append((metric, np.median(b), np.median(d), *np.quantile(boot, [0.025, 0.975]),
                         (d > 0).mean(), wilcoxon(d).pvalue if np.any(d) else 1.0))
        for row, q in zip(rows, bh([r[-1] for r in rows])):
            metric, base, d, lo, hi, up, p = row
            print(f"  {metric:26s} original {base:10.4f}  difference {d:+.4f} ({lo:+.4f} to {hi:+.4f}), "
                  f"{100 * d / base:+.2f}%  higher in {up:.0%}  p {p:.2g}  q {q:.2g}")

    def get(names, metric: str) -> np.ndarray:
        return np.array([value[s][metric] for s in names], dtype=float)

    compare(f"later child against the mean of two original parents, {len(children)} trios",
            [(get([c for c, _, _ in children], m),
              (get([f for _, f, _ in children], m) + get([x for _, _, x in children], m)) / 2) for m in METRICS])
    compare(f"later parent against original parent, {len(mixed)} couples",
            [(get([a for a, _ in mixed], m), get([b for _, b in mixed], m)) for m in METRICS])
    column = next(c for c in report["groups"]["columns"] if c["name"] == "sequencing_round")
    tests = column["tests"]
    print(f"\n--groups, unpaired: {sum(t['significant'] for t in tests)} of {len(tests)} tests have q < 0.05")
    for t in tests:
        if t["significant"]:
            g = next(g for g in t["groups"] if g["group"] == "added_698")
            print(f"  {t['metric']:26s} later {g['value']:.4f}  original {g['rest']:.4f}  q {t['q']:.2g}")


if __name__ == "__main__":
    main(*sys.argv[1:])
