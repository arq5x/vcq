"""Does the background of the `sharing` method explain its recall limit in a mixed cohort?

    python manuscript/sharing_background.py DATA_DIR CALLSET.bcf START_MB [START_MB ...]

`sharing` asks how often a child or parent carries the other's rare
variants. It subtracts the chance of receiving the allele from the other
parent, p / 2, with p the allele's frequency outside the family in the
whole cohort. For each 1 Mb piece this recomputes recall in parent-child
pairs, 2 * (shared - background) / sites, with p from the whole cohort and
with p from the pair's own superpopulation, by superpopulation and by how
many people outside the family carry the allele. At few carriers the
background is negligible, so both should agree there. All
records in the piece are used, and no vcq estimator is.
"""

import sys
from multiprocessing import Pool

import numpy as np
from cyvcf2 import VCF

from vcq.scan import reader

BINS = (1, 2, 6, 33, 161, 641)  # carriers outside the family; the last bin edge is 20% of the cohort
GROUPS = ("AFR", "AMR", "EAS", "EUR", "SAS")


def tables(data, order):
    """Superpopulation index per sample, and (child, father, mother) of each complete trio."""
    index = {s: i for i, s in enumerate(order)}
    group = {f[1]: f[6] for f in (line.split() for line in open(f"{data}/population.txt"))}
    trios = [[index[s] for s in f[:3]] for f in (line.split() for line in list(open(f"{data}/pedigree_info.txt"))[1:])
             if all(s in index for s in f[:3])]
    return np.array([GROUPS.index(group[s]) for s in order]), np.array(trios)


def piece(args):
    """Counts ``(group, bin, [sites, shared, background whole, background own])`` in one 1 Mb piece."""
    data, path, start = args
    order = reader.sample_names(path)
    group, trios = tables(data, order)
    size = np.bincount(group)
    out = np.zeros((len(GROUPS), len(BINS) - 1, 4))
    fam_group = group[trios[:, 0]]
    vcf = VCF(path, gts012=True)
    for v in vcf(f"chr22:{start * 1_000_000 + 1}-{(start + 1) * 1_000_000}"):
        g = v.gt_types.astype(np.int16)  # 0, 1, 2 alternate alleles; 3 unknown
        dose = np.where(g == 3, 0, g)
        carriers = int((dose > 0).sum())
        if carriers < 2 or carriers > BINS[-1] + 3:
            continue
        own = np.bincount(group, weights=dose)
        t, d = g[trios], dose[trios]
        outside = carriers - (d > 0).sum(axis=1)
        ok = (outside >= 1) & (outside < BINS[-1])
        if not ok.any():
            continue
        b = np.searchsorted(BINS, outside, side="right") - 1
        p_all = (own.sum() - d.sum(axis=1)) / (2 * (len(order) - 3))
        p_own = (own[fam_group] - d.sum(axis=1)) / (2 * (size[fam_group] - 3))
        for i, j in ((0, 1), (0, 2), (1, 0), (2, 0)):
            k = np.flatnonzero(ok & (t[:, i] == 1) & (t[:, j] != 3))
            for column, value in enumerate((np.ones(len(k)), t[k, j] > 0, p_all[k] / 2, p_own[k] / 2)):
                np.add.at(out, (fam_group[k], b[k], column), value)
    return out


def main():
    data, path, *starts = sys.argv[1:]
    with Pool(min(3, len(starts))) as pool:
        pieces = np.array(pool.map(piece, [(data, path, int(s)) for s in starts]))
    total = pieces.sum(axis=0)
    labels = [f"{a}-{b - 1}" for a, b in zip(BINS, BINS[1:], strict=False)] + ["all"]
    print("group\tcarriers\tsites\tshared\trecall_whole\trecall_own")
    for g, name in [*enumerate(GROUPS), (None, "ALL")]:
        rows = total.sum(axis=0) if g is None else total[g]
        for label, (n, s, whole, own) in zip(labels, [*rows, rows.sum(axis=0)], strict=True):
            if n:
                print(f"{name}\t{label}\t{n:.0f}\t{s / n:.4f}\t{2 * (s - whole) / n:.4f}\t{2 * (s - own) / n:.4f}")


if __name__ == "__main__":
    main()
