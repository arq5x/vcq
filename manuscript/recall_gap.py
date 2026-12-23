"""Why does `sharing` read a lower recall than `transmission`? Both, on the same variants.

    python manuscript/recall_gap.py DATA_DIR RUN CALLSET.bcf START_MB [START_MB ...]

For each trio's two parent-child pairs, by the share of unrelated people who
carry the allele and by variant type, recall as

* transmission: 2 * the share of het parents' alleles in the child, with the
  other parent hom-ref;
* sharing, parent to child and child to parent: 2 * (the share of one's het
  alleles the other carries - p / 2), with p the allele's frequency in the
  partner's superpopulation outside the trio.

Outside difficult regions. Each START_MB starts a 2 Mb piece.
"""

import gzip
import sys
from collections import Counter
from importlib import resources
from multiprocessing import Pool

import numpy as np
from cyvcf2 import VCF
from fixed_size import setup

BANDS = (0.05, 0.10, 0.20, 0.40, 1.01)
KINDS = ("snv", "indel", "shares a position")
METHODS = ("transmission", "parent to child", "child to parent")


def piece(args):
    """Counts ``(band, kind, method, [sites, shared, background])``."""
    data, run, path, start = args
    first, last = start * 1_000_000, start * 1_000_000 + 2_000_000
    region = f"chr22:{first + 1}-{last}"
    records = Counter(v.POS for v in VCF(path, samples=[])(region))
    vcf = VCF(path, gts012=True)
    unrelated, parents, _, _ = setup(data, run, vcf)
    group = {f[1]: f[6] for f in (line.split() for line in open(f"{data}/population.txt"))}
    code = np.unique([group[s] for s in vcf.samples], return_inverse=True)[1]
    size = np.bincount(code)
    rows = np.array([(p, c, o) for p, found in parents.items() for _, c, o in found])
    parent, child, other = rows.T
    trio_groups = code[rows]
    mask = np.zeros(last - first, dtype=bool)
    for line in gzip.open(resources.files("vcq").joinpath("data", "difficult", "GRCh38.bed.gz"), "rt"):
        f = line.split()
        if f[0] == "chr22" and int(f[2]) > first and int(f[1]) < last:
            mask[max(0, int(f[1]) - first) : int(f[2]) - first] = True
    out = np.zeros((len(BANDS) - 1, len(KINDS), len(METHODS), 3))
    for v in vcf(region):
        if v.POS <= first or mask[v.POS - 1 - first]:
            continue
        gt = v.gt_types
        g = gt[unrelated]
        band = np.searchsorted(BANDS, ((g == 1) | (g == 2)).mean(), side="right") - 1
        if band < 0:
            continue
        kind = 2 if records[v.POS] > 1 else 0 if v.is_snp else 1
        dose = np.where(gt == 3, 0, gt).astype(np.int64)
        total = np.bincount(code, weights=dose)
        gp, gc, go = gt[parent], gt[child], gt[other]

        def frequency(partner_column, total=total, dose=dose):
            mine = trio_groups[:, partner_column]
            same = trio_groups == mine[:, None]
            return (total[mine] - (dose[rows] * same).sum(axis=1)) / (2 * (size[mine] - same.sum(axis=1)))

        for m, (use, shared, p) in enumerate((
            ((gp == 1) & (go == 0) & (gc < 3), gc, None),
            ((gp == 1) & (gc < 3), gc, 1),
            ((gc == 1) & (gp < 3), gp, 0),
        )):
            out[band, kind, m, 0] += use.sum()
            out[band, kind, m, 1] += (shared[use] > 0).sum()
            if p is not None:
                out[band, kind, m, 2] += frequency(p)[use].sum() / 2
    return out


def main():
    data, run, path, *starts = sys.argv[1:]
    with Pool(8) as pool:
        total = sum(pool.map(piece, [(data, run, path, int(s)) for s in starts], chunksize=1))
    names = [f"{100 * a:.0f}-{min(100 * b, 100):.0f}%" for a, b in zip(BANDS, BANDS[1:], strict=False)]
    print("carried by\ttype\tshare of band\t" + "\t".join(METHODS))
    for b, name in enumerate(names):
        for k, kind in [*enumerate(KINDS), (slice(None), "all")]:
            cell = total[b, k] if isinstance(k, int) else total[b].sum(axis=0)
            share = cell[0, 0] / total[b, :, 0, 0].sum()
            recall = 2 * (cell[:, 1] - cell[:, 2]) / cell[:, 0]
            print(name, kind, f"{share:.3f}", *(f"{r:.4f}" for r in recall), sep="\t")
    print("share of all informative by band:", (total[:, :, 0, 0].sum(axis=1) / total[:, :, 0, 0].sum()).round(3))


if __name__ == "__main__":
    main()
