"""Experiment 1: compare the all-male cohort with two sex-balanced ones (``one_sex.sh``).

    python manuscript/one_sex.py DATA_DIR [TAG]
"""

from __future__ import annotations

import json
import os
import sys
from collections import Counter

import numpy as np

COHORTS = ("males", "balanced1", "balanced2")
METRICS = ("nonref_per_mb", "het_hom_ratio", "titv", "missing", "mean_het_allele_fraction")


def main(data: str, tag: str = "sex") -> None:
    reports = {n: json.load(open(os.path.join(data, "runs", f"{tag}-{n}", "report.json"))) for n in COHORTS}
    known = {f[0]: {"1": "male", "2": "female"}[f[3]]
             for f in [line.split() for line in open(os.path.join(data, "pedigree_info.txt"))][1:]}
    for name, r in reports.items():
        m, h = r["meta"], r["headline"]
        print(f"\n== {name}: {m['n_samples']} people, {m['n_spectrum']} unrelated, {m['n_trios']} trios "
              f"({m['n_trios_listed']} listed), X {m['x_mb']:.1f} Mb")
        print("  headline sex", h["cohort"]["sex"], "| note:", h["cohort"]["sex_note"])
        print("  red flags", [f"{f['key']}: {f['text']}" for f in h["red_flags"]])
        print("  recall:", h["recall"]["text"])
        print("  range of false calls per sample:", h["precision"]["range"])
        print("  hemizygous:", h["precision"]["hemizygous"])
        print("  skipped", [(s["estimator"], s["reason"]) for s in r["skipped"]])
        for e in r["estimates"]:
            print(f"    {e['estimator']:16s} {e['quantity']:12s} {e['value']:.4g} ({e['low']:.4g} to {e['high']:.4g})")
        rows = r["pedigree_check"].get("sex") or []
        print("  sex from X against the record:", Counter((known[x["sample"]], x["predicted_sex"]) for x in rows))
        print("  relative pairs:", Counter(p["relationship"] for p in r["pedigree_check"]["pairs"]))
    print("\nmedians")
    for metric in METRICS:
        v = {n: float(np.median([s[metric] for s in r["samples"]])) for n, r in reports.items()}
        print(f"  {metric:26s}", "  ".join(f"{n} {x:.4f}" for n, x in v.items()),
              f"  males against balanced1 {100 * (v['males'] / v['balanced1'] - 1):+.2f}%, "
              f"balanced2 {100 * (v['males'] / v['balanced2'] - 1):+.2f}%")


if __name__ == "__main__":
    main(*sys.argv[1:])
