"""Why silent loss raises transmission's false-call rate: the other parent's lost calls.

    python manuscript/silent_loss.py DATA_DIR

Reads one 5 Mb removed region (43 to 48 Mb) from the unaltered cohort and
from ``halfref``. For trios grouped by who was altered, gives the
transmission of common variants (5 to 50% allele frequency) from a het
parent whose partner is called homozygous reference.
"""

from __future__ import annotations

import sys

import numpy as np
from cyvcf2 import VCF


def main(data: str) -> None:
    altered = set(open(f"{data}/regions/half.txt").read().split())
    trios = [f[1:4] for f in (line.split() for line in open(f"{data}/runs/v25-MIXED/samples.ped"))
             if f[2] != "0" and f[3] != "0"]
    for name, path in (("unaltered", f"{data}/subsets/pass-MIXED.bcf"), ("halfref", f"{data}/regions/halfref.bcf")):
        vcf = VCF(path, gts012=True, threads=2)
        at = {s: i for i, s in enumerate(vcf.samples)}
        het, other, child, group = [], [], [], []
        for kid, father, mother in trios:
            for a, b in ((father, mother), (mother, father)):
                if all(s in at for s in (kid, a, b)) and a not in altered:  # an altered parent has no hets left
                    het.append(at[a]), other.append(at[b]), child.append(at[kid])
                    group.append(2 * (b in altered) + (kid in altered))
        group = np.array(group)
        seen, passed = np.zeros(4), np.zeros(4)
        for v in vcf("chr22:43000001-48000000"):
            g = v.gt_types
            called = g != 3
            if not 0.05 <= g[called].sum() / (2 * max(called.sum(), 1)) <= 0.5:
                continue
            use = (g[het] == 1) & (g[other] == 0) & (g[child] != 3)
            seen += np.bincount(group[use], minlength=4)
            passed += np.bincount(group[use & (g[child] > 0)], minlength=4)
        for i, label in enumerate(("neither altered", "child altered", "other parent altered", "both altered")):
            print(f"{name:10s} {label:22s} {int(seen[i]):8d} {passed[i] / max(seen[i], 1):.4f}")


if __name__ == "__main__":
    main(sys.argv[1])
