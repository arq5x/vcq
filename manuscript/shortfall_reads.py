"""Are uninherited rare alleles false in the parent, or missed in the child? Ask the reads.

    python manuscript/shortfall_reads.py DATA_DIR RUN CALLSET.bcf START_MB [START_MB ...]

One parent het, the other and the child judged as in transmission, by the
number of unrelated carriers. Two tables:

* transmission by the parent's allele fraction. False calls in the parent
  gather at low fractions; misses in the child lower every fraction alike.
* where the child is hom-ref, how often the child, and as a control the
  hom-ref other parent, has 2 or more reads with the allele, and 20% or more
  of its reads. A missed genotype leaves reads in the child only; a
  recurrent artifact leaves them in both.

Samples need 15 reads or more. Each START_MB starts a 2 Mb piece.
"""

import gzip
import sys
from importlib import resources
from multiprocessing import Pool

import numpy as np
from cyvcf2 import VCF
from fixed_size import setup

CLASSES = ((1, 1), (2, 5), (6, 60), (61, 257), (258, 10**9))
FRACTIONS = (0, 0.2, 0.3, 0.4, 0.5, 0.6, 1.01)


def piece(args):
    """By class: (fraction bin, [informative, sent]); (child | other, [n, 2+ reads, 20%+])."""
    data, run, path, start = args
    vcf = VCF(path, gts012=True)
    unrelated, parents, _, _ = setup(data, run, vcf)
    inside = set(unrelated.tolist())
    rows = np.array([(p, c, o) for p, found in parents.items() if p in inside for _, c, o in found])
    parent, child, other = rows.T
    first, last = start * 1_000_000, start * 1_000_000 + 2_000_000
    mask = np.zeros(last - first, dtype=bool)
    for line in gzip.open(resources.files("vcq").joinpath("data", "difficult", "GRCh38.bed.gz"), "rt"):
        f = line.split()
        if f[0] == "chr22" and int(f[2]) > first and int(f[1]) < last:
            mask[max(0, int(f[1]) - first) : int(f[2]) - first] = True
    sent = np.zeros((len(CLASSES), len(FRACTIONS) - 1, 2), dtype=int)
    reads = np.zeros((len(CLASSES), 2, 3), dtype=int)
    for v in vcf(f"chr22:{first + 1}-{last}"):
        if v.POS <= first or mask[v.POS - 1 - first]:
            continue
        gt = v.gt_types
        g = gt[unrelated]
        k = int(((g == 1) | (g == 2)).sum())
        if k == 0:
            continue
        use = np.flatnonzero((gt[parent] == 1) & (gt[other] == 0) & (gt[child] < 3))
        if len(use) == 0:
            continue
        i = next(i for i, (a, b) in enumerate(CLASSES) if a <= k <= b)
        ref, alt = v.gt_ref_depths, v.gt_alt_depths
        depth = np.where((ref >= 0) & (alt >= 0), ref + alt, 0)
        use = use[(depth[parent[use]] >= 15) & (depth[child[use]] >= 15) & (depth[other[use]] >= 15)]
        fraction = alt[parent[use]] / depth[parent[use]]
        b = np.searchsorted(FRACTIONS, fraction, side="right") - 1
        got = gt[child[use]] > 0
        np.add.at(sent[i], (b, 0), 1)
        np.add.at(sent[i], (b, 1), got)
        kept = use[~got]
        for j, who in enumerate((child[kept], other[kept])):
            reads[i, j] += len(who), (alt[who] >= 2).sum(), (alt[who] >= 0.2 * depth[who]).sum()
    return sent, reads


def main():
    data, run, path, *starts = sys.argv[1:]
    with Pool(4) as pool:
        parts = pool.map(piece, [(data, run, path, int(s)) for s in starts], chunksize=1)
    sent, reads = (sum(p[i] for p in parts) for i in range(2))
    names = [f"{a}-{b}" if b < 10**9 else f"{a}+" for a, b in CLASSES]
    print("carriers\tparent fraction\tinformative\tshare of class\treach the child")
    for i, name in enumerate(names):
        for lo, hi, (n, t) in zip(FRACTIONS, FRACTIONS[1:], sent[i], strict=False):
            print(f"{name}\t{lo:.1f}-{min(hi, 1):.1f}\t{n}\t{n / sent[i, :, 0].sum():.3f}\t{t / max(n, 1):.4f}")
        n, t = sent[i].sum(axis=0)
        print(f"{name}\tall\t{n}\t1\t{t / n:.4f}")
    print("carriers\twho\thom-ref\t2+ reads\t20%+ of reads")
    for i, name in enumerate(names):
        for who, (n, two, fifth) in zip(("child", "other parent"), reads[i], strict=True):
            print(f"{name}\t{who}\t{n}\t{two / n:.4f}\t{fifth / n:.4f}")


if __name__ == "__main__":
    main()
