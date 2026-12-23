"""Do children have fewer false calls than their parents, and does the batch matter?

    python manuscript/parent_or_child.py DATA_DIR RUN CALLSET.bcf START_MB [START_MB ...]

Uses variants that nobody outside a trio carries, outside difficult regions.

* parent: one parent het, the other hom-ref. The child has a real one half
  the time, so false share = 1 - 2 * share sent / recall.
* child: the child het. A real one is in a parent, so false share =
  1 - share found in either parent / recall. New germline mutations, about
  70 a genome or 1 in this chromosome, count as false here.

Recall is per type of variant, from ``sharing`` in RUN's report, capped at 1.
Also split by the carrier's sequencing round and by the share of the
carrier's reads with the allele (15 reads or more). Intervals are a
bootstrap over trios. Each START_MB starts a 2 Mb piece.
"""

import gzip
import json
import sys
from collections import Counter
from importlib import resources
from multiprocessing import Pool

import numpy as np
from cyvcf2 import VCF

FRACTIONS = (0, 0.3, 0.4, 0.5, 0.6, 1.01)


def band(b):
    return f"{100 * FRACTIONS[b]:.0f}-{min(100, 100 * FRACTIONS[b + 1]):.0f}% of reads"


def trios_of(data, samples):
    """Rows of child, father, mother indexes, and whether each sample is in the added round."""
    index = {s: i for i, s in enumerate(samples)}
    rows = [line.split()[:3] for line in open(f"{data}/pedigree_info.txt")][1:]
    trios = np.array([[index[s] for s in r] for r in rows if all(s in index for s in r)])
    added = {f[9] for f in (line.rstrip("\n").split("\t") for line in open(f"{data}/related.index"))
             if len(f) > 9 and not f[0].startswith("#")}
    return trios, np.array([s in added for s in samples])


def piece(args):
    """Counts ``(trio, role, type, fraction bin or 5 for thin, [calls, found])``; roles father, mother, child."""
    data, path, start = args
    first, last = start * 1_000_000, start * 1_000_000 + 2_000_000
    region = f"chr22:{first + 1}-{last}"
    records = Counter(v.POS for v in VCF(path, samples=[])(region))
    vcf = VCF(path, gts012=True)
    trios, _ = trios_of(data, vcf.samples)
    near = {}
    for t, row in enumerate(trios.tolist()):
        for s in row:
            near.setdefault(s, set()).add(t)
    mask = np.zeros(last - first, dtype=bool)
    for line in gzip.open(resources.files("vcq").joinpath("data", "difficult", "GRCh38.bed.gz"), "rt"):
        f = line.split()
        if f[0] == "chr22" and int(f[2]) > first and int(f[1]) < last:
            mask[max(0, int(f[1]) - first) : int(f[2]) - first] = True
    out = np.zeros((len(trios), 3, 3, 6, 2), dtype=np.int32)
    for v in vcf(region):
        if v.POS <= first or mask[v.POS - 1 - first]:
            continue
        gt = v.gt_types
        carriers = np.flatnonzero((gt == 1) | (gt == 2))
        if not 1 <= len(carriers) <= 3:
            continue
        inside = set.intersection(*(near.get(int(s), set()) for s in carriers))
        if not inside:
            continue
        kind = 2 if records[v.POS] > 1 else 0 if v.is_snp else 1
        ref, alt = v.gt_ref_depths, v.gt_alt_depths
        for t in inside:
            c, f, m = trios[t]
            if 3 in (gt[c], gt[f], gt[m]):
                continue
            for role, carrier, use, found in (
                (0, f, gt[f] == 1 and gt[m] == 0, gt[c] > 0),
                (1, m, gt[m] == 1 and gt[f] == 0, gt[c] > 0),
                (2, c, gt[c] == 1, gt[f] > 0 or gt[m] > 0),
            ):
                if use:
                    depth = ref[carrier] + alt[carrier]
                    b = 5 if depth < 15 else np.searchsorted(FRACTIONS, alt[carrier] / depth, side="right") - 1
                    out[t, role, kind, b] += (1, found)
    return out


def main():
    data, run, path, *starts = sys.argv[1:]
    report = json.load(open(f"{data}/runs/{run}/report.json"))
    sharing = next(e for e in report["estimates"] if e["estimator"] == "sharing" and e["quantity"] == "fp_per_mb")
    recall = np.array([min(1.0, t["sensitivity"]) for t in sharing["details"]["by_type"]])
    trios, added = trios_of(data, VCF(path).samples)
    with Pool(8) as pool:
        counts = sum(pool.map(piece, [(data, path, int(s)) for s in starts], chunksize=1))
    draws = np.random.default_rng(0).multinomial(len(trios), np.full(len(trios), 1 / len(trios)), size=500)

    def row(label, cells, half):
        """``cells`` is ``(trio, type, 2)``; ``half`` for parents, whose real calls are sent half the time."""
        expected = (cells[:, :, 0] * recall).sum(axis=1) * (0.5 if half else 1.0)
        found, calls = cells[:, :, 1].sum(axis=1), int(cells[:, :, 0].sum())
        if calls < 200:
            print(f"{label}\t{calls}\ttoo few")
            return
        share = 100 * (1 - found.sum() / expected.sum())
        low, high = np.nanpercentile(100 * (1 - (draws @ found) / (draws @ expected)), [2.5, 97.5])
        print(f"{label}\t{calls}\t{found.sum() / calls:.4f}\t{share:.1f} ({low:.1f} to {high:.1f})")

    print("who\tcalls\tfound in the relative\tfalse share, %")
    parents = counts[:, :2].sum(axis=1)
    row("parents", parents.sum(axis=2), True)
    row("children", counts[:, 2].sum(axis=2), False)
    for name, is_added in (("first 2,504", False), ("added 698", True)):
        cells = sum(counts[:, k].sum(axis=2) * (added[trios[:, k + 1]] == is_added)[:, None, None] for k in (0, 1))
        row(f"parents, {name}", cells, True)
        row(f"children, {name}", counts[:, 2].sum(axis=2) * (added[trios[:, 0]] == is_added)[:, None, None], False)
    for b in range(6):
        name = "under 15 reads" if b == 5 else band(b)
        row(f"parents, {name}", parents[:, :, b], True)
        row(f"children, {name}", counts[:, 2, :, b], False)


if __name__ == "__main__":
    main()
