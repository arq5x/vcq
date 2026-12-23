"""Why does the false-call rate rise when the cohort shrinks?

    python manuscript/cohort_size.py DATA_DIR CALLSET.bcf START_MB [START_MB ...]

Transmission counts false calls among singletons only. A false call that
recurs in a few people is not a singleton in 3,202 samples but can be one in
640. This takes singletons of the MIXED cohort (``one_ancestry.sh``) in
parents of its trios, outside difficult regions, and gives the share that
reaches the child by how many unrelated people in the rest of the full
cohort also carry the allele. No vcq estimator is used. Each START_MB is the
start of a 2 Mb piece.
"""

import gzip
import json
import sys
from importlib import resources
from multiprocessing import Pool

import numpy as np
from cyvcf2 import VCF

BINS = (0, 1, 2, 6, 21, 10**9)  # carriers in the rest of the cohort


def piece(args):
    """Counts ``(bin, [informative, transmitted])`` for one 2 Mb piece."""
    data, path, start = args
    vcf = VCF(path, gts012=True)
    index = {s: i for i, s in enumerate(vcf.samples)}
    rows = [line.split() for line in open(f"{data}/pedigree_info.txt")][1:]
    mixed = set(open(f"{data}/subsets/MIXED.txt").read().split())
    pruned = set()
    for run in ("chr22-pass", "pass-MIXED"):
        report = json.load(open(f"{data}/runs/{run}/report.json"))
        pruned |= {p["sample"] for p in report["spectrum"]["pruned"]}
    founders = [r[0] for r in rows if r[1] == "0" and r[2] == "0" and r[0] not in pruned]
    inside = np.array([index[s] for s in founders if s in mixed])
    rest = np.array([index[s] for s in founders if s not in mixed])
    by_parent = {}
    for child, father, mother in (r[:3] for r in rows):
        if {child, father, mother} <= mixed:
            by_parent.setdefault(index[father], []).append((index[child], index[mother]))
            by_parent.setdefault(index[mother], []).append((index[child], index[father]))
    regions = sorted((int(f[1]), int(f[2])) for f in (line.split() for line in gzip.open(
        resources.files("vcq").joinpath("data", "difficult", "GRCh38.bed.gz"), "rt")) if f[0] in ("chr22", "22"))
    starts = np.array([a for a, _ in regions])
    ends = np.maximum.accumulate(np.array([b for _, b in regions]))
    out = np.zeros((len(BINS) - 1, 2), dtype=int)
    first = start * 1_000_000
    for v in vcf(f"chr22:{first + 1}-{first + 2_000_000}"):
        k = np.searchsorted(starts, v.POS - 1, side="right") - 1
        if v.POS <= first or (k >= 0 and v.POS <= ends[k]):
            continue
        gt = v.gt_types
        g = gt[inside]
        het = np.flatnonzero(g == 1)
        if len(het) != 1 or (g == 2).any():
            continue
        others = int(((gt[rest] == 1) | (gt[rest] == 2)).sum())
        b = np.searchsorted(BINS, others, side="right") - 1
        for child, other in by_parent.get(int(inside[het[0]]), []):
            if gt[other] == 0 and gt[child] in (0, 1):
                out[b] += (1, gt[child] == 1)
    return out


def main():
    data, path, *starts = sys.argv[1:]
    with Pool(4) as pool:
        total = sum(pool.map(piece, [(data, path, int(s)) for s in starts], chunksize=1))
    print("carriers elsewhere\tinformative\ttransmitted")
    for label, (n, t) in zip(["0", "1", "2-5", "6-20", "21+", "all"], [*total, total.sum(axis=0)], strict=True):
        p = t / n
        print(f"{label}\t{n}\t{p:.4f} +- {1.96 * (p * (1 - p) / n) ** 0.5:.4f}")


if __name__ == "__main__":
    main()
