"""Can a large cohort predict the transmission estimate of a smaller one?

    python manuscript/fixed_size.py DATA_DIR RUN CALLSET.bcf SIZE[,SIZE...] START_MB [START_MB ...]

An allele carried by k of the N unrelated samples is a singleton of a given
carrier in a random subset of n with probability C(N-k, n-1) / C(N-1, n-1).
Weighting every informative parent by that probability gives transmission,
and singletons per person per Mb, as if the cohort had n unrelated samples,
while keeping every trio. RUN is the vcq run of CALLSET under DATA_DIR/runs,
for its pruned samples and common transmission rate. Each START_MB starts a
2 Mb piece. Intervals are a bootstrap over trios.
"""

import gzip
import json
import sys
from importlib import resources
from multiprocessing import Pool

import numpy as np
from cyvcf2 import VCF
from scipy.special import gammaln

MAX_K = 600


def setup(data, run, vcf):
    """Unrelated samples, and per het parent its (trio, child, other parent)."""
    index = {s: i for i, s in enumerate(vcf.samples)}
    rows = [line.split()[:3] for line in open(f"{data}/pedigree_info.txt")][1:]
    rows = [r for r in rows if r[0] in index]
    report = json.load(open(f"{data}/runs/{run}/report.json"))
    pruned = {p["sample"] for p in report["spectrum"]["pruned"]}
    unrelated = np.array([index[s] for s, f, m in rows if f not in index and m not in index and s not in pruned])
    trios = [r for r in rows if r[1] in index and r[2] in index]
    parents = {}
    for t, (child, father, mother) in enumerate(trios):
        parents.setdefault(index[father], []).append((t, index[child], index[mother]))
        parents.setdefault(index[mother], []).append((t, index[child], index[father]))
    common = next(e for e in report["estimates"] if e["estimator"] == "transmission")["details"]["t_common"]
    return unrelated, parents, len(trios), common


def piece(args):
    """Sites by carriers, and informative and transmitted by trio and carriers; and Mb covered."""
    data, run, path, start = args
    vcf = VCF(path, gts012=True)
    unrelated, parents, n_trios, _ = setup(data, run, vcf)
    member = np.zeros(len(vcf.samples), dtype=bool)
    member[[p for p in parents if p in set(unrelated.tolist())]] = True
    first, last = start * 1_000_000, start * 1_000_000 + 2_000_000
    mask = np.zeros(last - first, dtype=bool)
    for line in gzip.open(resources.files("vcq").joinpath("data", "difficult", "GRCh38.bed.gz"), "rt"):
        f = line.split()
        if f[0] == "chr22" and int(f[2]) > first and int(f[1]) < last:
            mask[max(0, int(f[1]) - first) : int(f[2]) - first] = True
    sites = np.zeros(MAX_K + 1)
    counts = np.zeros((n_trios, MAX_K + 1, 2), dtype=np.int32)
    for v in vcf(f"chr22:{first + 1}-{last}"):
        if v.POS <= first or mask[v.POS - 1 - first]:
            continue
        gt = v.gt_types
        g = gt[unrelated]
        k = int(((g == 1) | (g == 2)).sum())
        if not 1 <= k <= MAX_K:
            continue
        sites[k] += 1
        for parent in np.flatnonzero(member & (gt == 1)):
            for t, child, other in parents[parent]:
                if gt[other] == 0 and gt[child] in (0, 1):
                    counts[t, k, 0] += 1
                    counts[t, k, 1] += gt[child] == 1
    return sites, counts, (~mask).sum() / 1e6


def log_choose(a, b):
    """Log binomial coefficient, -inf where a < b."""
    out = np.full(np.shape(a), -np.inf)
    ok = a >= b
    out[ok] = gammaln(a[ok] + 1) - gammaln(b + 1) - gammaln(a[ok] - b + 1)
    return out


def main():
    data, run, path, sizes, *starts = sys.argv[1:]
    unrelated, _, n_trios, common = setup(data, run, VCF(path))
    total = len(unrelated)
    with Pool(4) as pool:
        parts = pool.map(piece, [(data, run, path, int(s)) for s in starts], chunksize=1)
    sites, counts, mb = (sum(p[i] for p in parts) for i in range(3))
    k = np.arange(MAX_K + 1)
    draws = np.random.default_rng(0).multinomial(n_trios, np.full(n_trios, 1 / n_trios), size=500)
    print(f"{run}: {total} unrelated, {n_trios} trios, {mb:.1f} Mb, common transmission {common:.4f}")
    print("carriers\tinformative\ttransmitted\tlow\thigh")
    for lo, hi in ((1, 1), (2, 2), (3, 5), (6, 10), (11, 25), (26, 60), (61, 150), (151, 600)):
        by_trio = counts[:, lo : hi + 1].sum(axis=1)
        boot = draws @ by_trio
        low, high = np.percentile(boot[:, 1] / boot[:, 0], [2.5, 97.5])
        inf, sent = by_trio.sum(axis=0)
        print(f"{lo}-{hi}\t{inf}\t{sent / inf:.4f}\t{low:.4f}\t{high:.4f}")
    print("size\tsingletons_per_mb\tfalse_share\tfalse_per_mb\tlow\thigh")
    for n in [*(int(s) for s in sizes.split(",")), total]:
        if n > total:
            continue
        weight = np.exp(log_choose(total - k, n - 1) - log_choose(np.array([total - 1]), n - 1))
        weight[0] = 0
        singles = float((sites * k * weight).sum()) / total / mb  # per member of the subset
        per_trio = np.einsum("tkc,k->tc", counts, weight)
        share = 1 - per_trio[:, 1].sum() / per_trio[:, 0].sum() / common
        boot = draws @ per_trio
        low, high = np.percentile(1 - boot[:, 1] / boot[:, 0] / common, [2.5, 97.5])
        print(f"{n}\t{singles:.2f}\t{share:.4f}\t{share * singles:.3f}\t{low * singles:.3f}\t{high * singles:.3f}")


if __name__ == "__main__":
    main()
