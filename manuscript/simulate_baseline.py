"""Which variants should singletons be compared with, to count false calls by transmission?

    python manuscript/simulate_baseline.py [REPLICATES]

Simulates 600 trios and 1,300 more unrelated people at independent sites
(allele frequency density 1/x), then adds known errors: hets missed (called
hom-ref) at a rate that may differ between rare (< 5%) and common alleles,
false singletons, and false alleles that recur without being inherited.
Applies transmission's formula, 1 - t_singleton / t_baseline, with vcq's
baseline (alleles at 5% or more) and with alleles of 2 to 60 carriers.
Genotypes are simulated directly: this tests the formula, not vcq's code.
"""

import sys
from multiprocessing import Pool

import numpy as np

TRIOS, OTHERS, SITES = 600, 1300, 60_000
UNRELATED = 2 * TRIOS + OTHERS
#: name: (miss rate rare, miss rate common, false share of singletons, false share of recurrent rare alleles)
SCENARIOS = {
    "no errors but 1.5% missed": (0.015, 0.015, 0.0, 0.0),
    "no false calls, 5% missed everywhere": (0.05, 0.05, 0.0, 0.0),
    "4% false singletons, 1.5% missed": (0.015, 0.015, 0.04, 0.0),
    "no false calls, rare missed more (5% v 1.5%)": (0.05, 0.015, 0.0, 0.0),
    "4% false singletons, rare missed more": (0.05, 0.015, 0.04, 0.0),
    "4% false at every rare frequency": (0.015, 0.015, 0.04, 0.04),
}


def replicate(args):
    """Per class (singleton, 2-60 carriers, common): informative and transmitted; and true false share."""
    name, seed = args
    miss_rare, miss_common, false_single, false_recurrent = SCENARIOS[name]
    rng = np.random.default_rng(seed)
    out, false_seen = np.zeros((3, 2)), 0
    father, mother = np.arange(TRIOS), np.arange(TRIOS, 2 * TRIOS)
    low = 1 / (4 * UNRELATED)
    for _ in range(SITES // 2000):
        p = low * (0.5 / low) ** rng.random(2000)
        hap = rng.random((2000, UNRELATED, 2)) < p[:, None, None]
        pick = rng.integers(0, 2, (2000, TRIOS, 2))
        child = (np.take_along_axis(hap[:, father], pick[:, :, :1], 2)[:, :, 0].astype(np.int8)
                 + np.take_along_axis(hap[:, mother], pick[:, :, 1:], 2)[:, :, 0])
        g = np.concatenate([hap.sum(axis=2, dtype=np.int8), child], axis=1)
        carriers = (g[:, :UNRELATED] > 0).sum(axis=1)
        # A false allele keeps its carrier count but is dealt out at random, uninherited.
        share = np.where(carriers == 1, false_single, np.where(p < 0.05, false_recurrent, 0.0))
        false = rng.random(2000) < share
        for s in np.flatnonzero(false):
            g[s] = 0
            g[s, rng.choice(UNRELATED, carriers[s], replace=False)] = 1
            g[s, UNRELATED:] = rng.random(TRIOS) < carriers[s] / UNRELATED if carriers[s] > 1 else 0
        miss = np.where(p < 0.05, miss_rare, miss_common)[:, None] * ~false[:, None]
        g[(g == 1) & (rng.random(g.shape) < miss)] = 0
        u, c = g[:, :UNRELATED], g[:, UNRELATED:]
        k = (u > 0).sum(axis=1)
        af = u.sum(axis=1) / (2 * UNRELATED)
        f, m = u[:, father], u[:, mother]
        informative = ((f == 1) & (m == 0)) | ((m == 1) & (f == 0))
        for i, use in enumerate((k == 1, (k >= 2) & (k <= 60), af >= 0.05)):
            out[i] += informative[use].sum(), (informative[use] & (c[use] > 0)).sum()
        false_seen += informative[(k == 1) & false].sum()
    return name, out, false_seen


def main():
    replicates = int(sys.argv[1]) if len(sys.argv) > 1 else 20
    jobs = [(name, seed) for name in SCENARIOS for seed in range(replicates)]
    with Pool(8) as pool:
        results = pool.map(replicate, jobs, chunksize=1)
    print("scenario\tt singleton\tt 2-60\tt common\ttrue false %\tby common %\tby 2-60 %")
    for name in SCENARIOS:
        counts = np.array([r[1] for r in results if r[0] == name])
        false = np.array([r[2] for r in results if r[0] == name])

        def shares(idx, counts=counts, false=false):
            c = counts[idx].sum(axis=0)
            t = c[:, 1] / c[:, 0]
            return *t, 100 * false[idx].sum() / c[0, 0], 100 * (1 - t[0] / t[2]), 100 * (1 - t[0] / t[1])

        value = shares(np.arange(replicates))
        rng = np.random.default_rng(0)
        sd = np.std([shares(rng.integers(0, replicates, replicates)) for _ in range(300)], axis=0)
        print(name, *(f"{v:.3f}" for v in value[:3]), f"{value[3]:.1f}",
              *(f"{v:.1f} +- {1.96 * e:.1f}" for v, e in zip(value[4:], sd[4:], strict=True)), sep="\t")


if __name__ == "__main__":
    main()
