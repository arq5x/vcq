"""Do singletons that failed GATK's filter reach children as often as those that passed?

    python manuscript/filtered_transmission.py DATA_DIR CALLSET.bcf START_MB END_MB

A direct check on experiment 0, using no vcq estimator. A singleton is an
allele with one het among the unrelated samples of vcq's own PASS run, in a
parent of a trio whose other parent is homozygous reference. A real one
reaches the child half the time; a false one never does. Difficult regions
are left out, as in vcq's main estimates. Also counts the parent's allele
fraction for alleles the child got ("sent") and did not get ("kept").
Prints counts, so runs can be added.
"""

import gzip
import json
import sys
from collections import Counter
from importlib import resources

import numpy as np
from cyvcf2 import VCF

data, path, start, end = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
report = json.load(open(f"{data}/runs/chr22-pass/report.json"))
pruned = {p["sample"] for p in report["spectrum"]["pruned"]}
vcf = VCF(path, gts012=True, threads=1)
index = {s: i for i, s in enumerate(vcf.samples)}
rows = [line.split() for line in open(f"{data}/pedigree_info.txt")][1:]
founder = np.array([index[r[0]] for r in rows if r[1] == "0" and r[2] == "0" and r[0] not in pruned])
trios = [(index[r[0]], index[r[1]], index[r[2]]) for r in rows if r[1] in index and r[2] in index]
by_parent: dict[int, list[tuple[int, int]]] = {}
for child, father, mother in trios:
    by_parent.setdefault(father, []).append((child, mother))
    by_parent.setdefault(mother, []).append((child, father))

intervals = []
for line in gzip.open(resources.files("vcq").joinpath("data", "difficult", "GRCh38.bed.gz"), "rt"):
    f = line.split()
    if f[0] in ("chr22", "22"):
        intervals.append((int(f[1]), int(f[2])))
intervals.sort()
starts = np.array([a for a, _ in intervals])
ends = np.maximum.accumulate(np.array([b for _, b in intervals]))

out = Counter()
for v in vcf(f"chr22:{start * 1_000_000 + 1}-{end * 1_000_000}"):
    if v.POS <= start * 1_000_000:
        continue
    k = np.searchsorted(starts, v.POS - 1, side="right") - 1
    if k >= 0 and v.POS <= ends[k]:
        continue
    gt = v.gt_types
    f = gt[founder]
    het = np.flatnonzero(f == 1)
    if len(het) != 1 or (f == 2).any():
        continue
    parent = int(founder[het[0]])
    status = "pass" if v.FILTER is None else "failed"
    kind = "snv" if v.is_snp else "indel"
    out[f"{status} {kind} singletons"] += 1
    for child, other in by_parent.get(parent, []):
        if gt[other] == 0 and gt[child] in (0, 1):
            out[f"{status} {kind} informative"] += 1
            out[f"{status} {kind} transmitted"] += int(gt[child] == 1)
            ref, alt = v.gt_ref_depths[parent], v.gt_alt_depths[parent]
            if ref >= 0 and alt >= 0 and ref + alt >= 20:  # the parent's allele fraction, in tenths
                fate = "sent" if gt[child] == 1 else "kept"
                out[f"{status} {kind} {fate} af{min(int(10 * alt / (ref + alt)), 9)}"] += 1
                out[f"{status} {kind} {fate} {'ti' if v.is_transition else 'other'}"] += 1
print(json.dumps(out))
