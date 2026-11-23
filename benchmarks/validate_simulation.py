"""Compare vcq's estimates with known truth on simulated callsets.

Usage::

    python benchmarks/validate_simulation.py [out_dir] [seed]

Simulates one cohort called in three modes, runs vcq on each, and prints a
Markdown table of estimated versus true rates. This is the simulation layer
of the validation plan; real-data validation (pedigree truth, GIAB) comes
next and needs data that is not in this repository.
"""

from __future__ import annotations

import sys

import vcq
from vcq.config import BUILDS, RunConfig
from vcq.expectations.empirical import build_bundle
from vcq.simulate import simulate


def main(out_dir: str = "data/validation", seed: int = 1) -> None:
    manifest = simulate(out_dir, seed=seed)
    bundle = f"{out_dir}/bundle.json"
    build_bundle(manifest["panel"], RunConfig(genome=BUILDS["sim"])).save(bundle)

    print("| Mode | Quantity | Estimator | Estimate | 95% interval | Truth |")
    print("| --- | --- | --- | --- | --- | --- |")
    for label, info in manifest["modes"].items():
        r = vcq.run(info["vcf"], build="sim", pedigree=manifest["ped"], controls=manifest["controls"],
                    bundle=bundle, truth=info["truth"], window=250_000)
        for e in sorted(r.estimates, key=lambda e: (e.quantity.value, e.estimator)):
            digits = 2 if e.quantity.value == "fp_per_mb" else 3
            print(f"| {label} | {e.quantity.value} | {e.estimator} | {e.value:.{digits}f} | "
                  f"{e.low:.{digits}f} to {e.high:.{digits}f} | {r.truth[e.quantity.value]:.{digits}f} |")
        s = r.score
        print(f"| {label} | score | pooled (grade {s.grade}) | {s.value:.1f} | "
              f"{s.low:.1f} to {s.high:.1f} | {r.truth['score']:.1f} |")


if __name__ == "__main__":
    main(*(sys.argv[1:2] or ["data/validation"]), *(int(a) for a in sys.argv[2:3]))
