"""Compare vcq's estimates with known truth on simulated callsets.

Usage::

    python benchmarks/validate_simulation.py [out_dir] [seed] [--assay exome]

Simulates one cohort called in three modes, runs vcq on each, and prints a
Markdown table of estimated versus true rates, then a table of how well the
estimators agree (vcq.scoring.fit). This is the simulation layer
of the validation plan; real-data validation (pedigree truth, GIAB) comes
next and needs data that is not in this repository.
"""

from __future__ import annotations

import sys

import vcq
from vcq.config import BUILDS, SIMULATED, RunConfig
from vcq.expectations.empirical import build_bundle
from vcq.scan.territory import Territory
from vcq.simulate import EXOME_CHROM_LENGTH, simulate


def main(out_dir: str = "data/validation", seed: int = 1, assay: str = "genome") -> None:
    exome = assay == "exome"
    manifest = simulate(out_dir, seed=seed, assay=assay,
                        **({"chrom_length": EXOME_CHROM_LENGTH} if exome else {}))
    bundle = f"{out_dir}/bundle.json"
    territory = Territory.from_bed(manifest["targets"], manifest["padding"], SIMULATED) if exome else None
    build_bundle(manifest["panel"], RunConfig(genome=BUILDS["sim"]), territory).save(bundle)
    extra = {"assay": "exome", "targets": manifest["targets"], "padding": manifest["padding"]} if exome else {}

    agreement = []
    print("| Mode | Quantity | Estimator | Estimate | 95% interval | Truth |")
    print("| --- | --- | --- | --- | --- | --- |")
    for label, info in manifest["modes"].items():
        r = vcq.run(info["vcf"], build="sim", pedigree=manifest["ped"], controls=manifest["controls"],
                    bundle=bundle, truth=info["truth"], window=250_000, **extra)
        for e in sorted(r.estimates, key=lambda e: (e.quantity.value, e.estimator)):
            digits = 2 if e.quantity.value == "fp_per_mb" else 3
            print(f"| {label} | {e.quantity.value} | {e.estimator} | {e.value:.{digits}f} | "
                  f"{e.low:.{digits}f} to {e.high:.{digits}f} | {r.truth[e.quantity.value]:.{digits}f} |")
        s = r.score
        print(f"| {label} | score | pooled (grade {s.grade}) | {s.value:.1f} | "
              f"{s.low:.1f} to {s.high:.1f} | {r.truth['score']:.1f} |")
        for quantity, h in r.fit["heterogeneity"].items():
            worst = max(h["influence"], key=lambda i: abs(i["loo_residual"] or 0))
            agreement.append(
                f"| {label} | {quantity} | {h['k']} | {h['q']:.1f} | {h['p']:.2g} | {h['i2']:.2f} | "
                f"{'yes' if h['flagged'] else 'no'} | {worst['estimator']} ({worst['loo_residual']:+.1f}) |")
        a = r.fit["agreement"]
        agreement.append(f"| {label} | agreement index {a['index']:.0f} | | {a['q']:.1f} | {a['p']:.2g} | | "
                         f"{', '.join(a['flagged']) or 'none'} | |")

    print()
    print("| Mode | Quantity | k | Q | p | I² | Flagged | Largest leave-one-out residual |")
    print("| --- | --- | --- | --- | --- | --- | --- | --- |")
    print("\n".join(agreement))


if __name__ == "__main__":
    args = sys.argv[1:]
    assay = "genome"
    if "--assay" in args:
        i = args.index("--assay")
        assay = args[i + 1]
        del args[i : i + 2]
    main(*(args[:1] or ["data/validation"]), *(int(a) for a in args[1:2]), assay=assay)
