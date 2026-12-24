"""Experiment 1, exploratory: does ``allele_fraction`` depend on a few people's sex?

    python manuscript/error_shape.py DATA_DIR

Refits the estimator from each ``sex-*`` report, with the error shape learned
from "male" X hets as run, and with the assumed shape, which vcq uses when
males have too few.
"""

from __future__ import annotations

import json
import os
import sys

import numpy as np

from vcq.estimators.allele_fraction import default_error_shape, mixture_fraction


def main(data: str) -> None:
    for name in ("males", "balanced1", "balanced2"):
        report = json.load(open(os.path.join(data, "runs", f"sex-{name}", "report.json")))
        e = next(x for x in report["estimates"] if x["estimator"] == "allele_fraction")
        d = e["details"]
        real, used, test = (np.array(d[k]) for k in ("real", "error", "test"))
        assumed = default_error_shape(len(real)) + 1e-6
        assumed = assumed / assumed.sum()
        members = {s["sample"] for s in report["samples"] if s["founder"]} - {
            p if isinstance(p, str) else p["sample"] for p in report["spectrum"]["pruned"]}
        rate = e["n"] / len(members) / report["meta"]["autosome_mb"]
        reset = [x for x in report["pedigree_check"]["sex"] if x["contradicts"]]
        hets = {s["sample"]: s["x_het"] for s in report["samples"]}
        print(f"{name}: {len(reset)} people read as another sex, with {sum(hets[x['sample']] for x in reset)} X hets; "
              f"error shape {'learned' if d['error_shape_learned'] else 'assumed'}; share of hets under 30% of reads: "
              f"real {real[:6].sum():.3f}, error shape used {used[:6].sum():.3f}, assumed {assumed[:6].sum():.3f}")
        again, other = (rate * mixture_fraction(test, real, shape) for shape in (used, assumed))
        print(f"  false calls per Mb: as run {e['value']:.3g}, refit as run {again:.3g}, "
              f"with the assumed shape {other:.3g}")


if __name__ == "__main__":
    main(*sys.argv[1:])
