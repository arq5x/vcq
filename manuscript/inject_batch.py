"""Experiment 2: alter half of the MIXED chr22 cohort in one known way.

    python manuscript/inject_batch.py DATA_DIR REF.fa [--kinds ref mis ...] [--processes 8]
        [--region START_MB END_MB]

Writes to ``DATA_DIR/batch/``: ``altered.txt`` (half of each superpopulation,
at random) and one callset per error type and size (``DOSES``). Every size
uses the same random draws, so a larger dose contains the smaller ones.

``ref`` and ``mis`` turn heterozygous calls into 0/0 and ./.; ``bias`` thins
their alternate reads (AD and DP; the genotype stays); ``oxidation`` adds
false C>A (G>T) calls, each at a new site in one person, away from existing
records and difficult regions, with 20% of about 30 reads.
"""

from __future__ import annotations

import argparse
import gzip
import multiprocessing as mp
import os
import subprocess

import numpy as np
from cyvcf2 import VCF, Writer

import vcq

DOSES = {"ref": (0.005, 0.01, 0.02, 0.05), "mis": (0.005, 0.01, 0.02, 0.05), "bias": (0.01, 0.03, 0.05, 0.10),
         "oxidation": (0.1, 0.3, 1.0, 3.0)}
MAIN_MB = 42.185033  # vcq's main slice of chr22, its per-Mb denominator
STEP = 3_000_000
SEED = 2


def name(kind: str, dose: float) -> str:
    return f"{kind}-{dose:g}"


def choose(data: str, samples: list[str]) -> np.ndarray:
    """Half of each superpopulation, as a bool mask over ``samples``."""
    group = {f[1]: f[6] for f in (line.split() for line in open(os.path.join(data, "population.txt")))}
    labels = np.array([group[s] for s in samples])
    rng = np.random.default_rng(SEED)
    mask = np.zeros(len(samples), dtype=bool)
    for g in sorted(set(labels)):
        members = np.flatnonzero(labels == g)
        mask[rng.choice(members, len(members) // 2, replace=False)] = True
    return mask


def alter(task: tuple) -> list[str]:
    """One stretch of chr22 for one error type: a BCF per dose, and how many calls were changed."""
    path, out, kind, start, mask = task
    vcf = VCF(path, gts012=True)
    names = [os.path.join(out, "parts", f"{name(kind, d)}.{start:09d}.bcf") for d in DOSES[kind]]
    writers = [Writer(p, vcf, mode="wb") for p in names]
    rng = np.random.default_rng([SEED, sorted(DOSES).index(kind), start])
    changed = np.zeros(len(names), dtype=int)
    hets = 0
    for v in vcf(f"chr22:{start + 1}-{start + STEP}"):
        if not start < v.POS <= start + STEP:
            continue
        het = np.flatnonzero((v.gt_types == 1) & mask)
        hets += len(het)
        if kind == "bias":
            if len(het):
                ad, dp = v.format("AD").copy(), v.format("DP").copy()
                alt = np.maximum(ad[het, 1], 0)
                # One uniform per read, so the reads lost at a small dose are lost at every larger one.
                reads = rng.random(int(alt.sum()))
                owner = np.repeat(np.arange(len(het)), alt)
            for i, (w, dose) in enumerate(zip(writers, DOSES[kind])):
                if len(het):
                    lost = np.bincount(owner[reads < dose], minlength=len(het)).astype(ad.dtype)
                    new_ad, new_dp = ad.copy(), dp.copy()
                    new_ad[het, 1] = np.where(ad[het, 1] >= 0, ad[het, 1] - lost, ad[het, 1])
                    new_dp[het, 0] = np.where(dp[het, 0] >= 0, np.maximum(dp[het, 0] - lost, 0), dp[het, 0])
                    v.set_format("AD", new_ad)
                    v.set_format("DP", new_dp)
                    changed[i] += lost.sum()
                w.write_record(v)
            continue
        u = rng.random(len(het))
        allele = 0 if kind == "ref" else -1
        genotypes = None
        for i, (w, dose) in enumerate(zip(writers, DOSES[kind])):
            hit = het[u < dose]  # nested, so the record is altered further at each dose
            if len(hit):
                genotypes = v.genotypes if genotypes is None else genotypes
                for s in hit:
                    genotypes[s] = [allele, allele, False]
                v.genotypes = genotypes
                changed[i] += len(hit)
            w.write_record(v)
    for w in writers:
        w.close()
    return [f"{p}\t{c}\t{hets}" for p, c in zip(names, changed)]


def taken(path: str, size: int) -> np.ndarray:
    """Bases of chr22 no false call may use: near a record, or in a difficult region."""
    bad = np.zeros(size + 2, dtype=bool)
    text = subprocess.run(["bcftools", "query", "-f", "%POS\t%REF\n", path], capture_output=True, text=True, check=True)
    for line in text.stdout.splitlines():
        pos, ref = line.split("\t")
        bad[max(int(pos) - 1, 0): int(pos) + len(ref) + 1] = True
    bed = os.path.join(os.path.dirname(vcq.__file__), "data", "difficult", "GRCh38.bed.gz")
    for line in gzip.open(bed, "rt"):
        f = line.split()
        if f and f[0] in ("chr22", "22"):
            bad[int(f[1]) + 1: int(f[2]) + 1] = True
    return bad


def oxidation(path: str, ref: str, out: str, mask: np.ndarray, samples: list[str]) -> None:
    """The false calls alone, one small BCF per dose; :func:`main` adds them to the callset."""
    fasta = subprocess.run(["samtools", "faidx", ref, "chr22"], capture_output=True, text=True, check=True).stdout
    bases = np.frombuffer(("N" + "".join(fasta.split("\n")[1:]).upper()).encode(), dtype=np.uint8)
    free = ~taken(path, len(bases))[: len(bases)]
    sites = np.flatnonzero(free & ((bases == ord("C")) | (bases == ord("G"))))
    rng = np.random.default_rng([SEED, 99])
    top = max(DOSES["oxidation"])
    people = np.flatnonzero(mask)
    counts = rng.poisson(top * MAIN_MB, len(people))
    chosen = rng.choice(sites, counts.sum(), replace=False)
    owner = np.repeat(people, counts)
    u = rng.random(len(chosen))
    depth = np.maximum(rng.poisson(30, len(chosen)), 10)
    alt = np.maximum(rng.binomial(depth, 0.2), 3)
    header = subprocess.run(["bcftools", "view", "-h", path], capture_output=True, text=True, check=True).stdout
    blank = ["0/0:30,0:30"] * len(samples)
    order = np.argsort(chosen)
    for dose in DOSES["oxidation"]:
        target = os.path.join(out, "parts", f"{name('oxidation', dose)}.new.bcf")
        with subprocess.Popen(["bcftools", "view", "-Ob", "-o", target, "-"], stdin=subprocess.PIPE, text=True) as p:
            p.stdin.write(header)
            for i in order[u[order] < dose / top]:
                base = chr(bases[chosen[i]])
                row = blank.copy()
                row[owner[i]] = f"0/1:{depth[i] - alt[i]},{alt[i]}:{depth[i]}"
                p.stdin.write(f"chr22\t{chosen[i]}\t.\t{base}\t{'A' if base == 'C' else 'T'}\t100\tPASS\t.\tGT:AD:DP\t"
                              + "\t".join(row) + "\n")
        if p.returncode:
            raise RuntimeError(f"bcftools could not write {target}")
        subprocess.run(["bcftools", "index", "-f", target], check=True)
        print(f"{name('oxidation', dose)}: {int((u < dose / top).sum())} false calls", flush=True)


def finish(task: tuple) -> None:
    """Join one callset's parts, index it and drop the parts."""
    path, out, kind, dose, starts = task
    target = os.path.join(out, f"{name(kind, dose)}.bcf")
    if kind == "oxidation":
        parts = [os.path.join(out, "parts", f"{name(kind, dose)}.new.bcf")]
        subprocess.run(["bcftools", "concat", "-a", "-Ob", "-o", target, path, *parts], check=True, capture_output=True)
        parts.append(parts[0] + ".csi")
    else:
        parts = [os.path.join(out, "parts", f"{name(kind, dose)}.{s:09d}.bcf") for s in starts]
        subprocess.run(["bcftools", "concat", "--naive", "-Ob", "-o", target, *parts], check=True, capture_output=True)
    subprocess.run(["bcftools", "index", "-f", target], check=True)
    for part in parts:
        os.remove(part)


def main(data: str, ref: str, processes: int, region: tuple[int, int], kinds: list[str]) -> None:
    path = os.path.join(data, "subsets", "pass-MIXED.bcf")
    out = os.path.join(data, "batch")
    os.makedirs(os.path.join(out, "parts"), exist_ok=True)
    samples = VCF(path).samples
    mask = choose(data, samples)
    with open(os.path.join(out, "altered.txt"), "w") as handle:
        handle.write("\n".join(s for s, m in zip(samples, mask) if m) + "\n")
    starts = list(range(region[0] * 1_000_000, region[1] * 1_000_000, STEP))
    tasks = [(path, out, kind, s, mask) for kind in kinds if kind != "oxidation" for s in starts]
    totals: dict[str, np.ndarray] = {}
    with mp.get_context("spawn").Pool(processes) as pool:
        added = pool.apply_async(oxidation, (path, ref, out, mask, samples)) if "oxidation" in kinds else None
        for rows in pool.imap_unordered(alter, tasks, chunksize=1):
            for row in rows:
                part, *numbers = row.split("\t")
                key = os.path.basename(part).rsplit(".", 2)[0]
                totals[key] = totals.get(key, 0) + np.array(numbers, dtype=int)
        if added:
            added.get()
        for key, (changed, hets) in sorted(totals.items()):
            print(f"{key}: {changed} {'reads' if key.startswith('bias') else 'calls'} changed at {hets} het calls")
        pool.map(finish, [(path, out, kind, d, starts) for kind in kinds for d in DOSES[kind]], chunksize=1)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("data")
    parser.add_argument("ref")
    parser.add_argument("--kinds", nargs="+", choices=list(DOSES), default=list(DOSES))
    parser.add_argument("--processes", type=int, default=8)
    parser.add_argument("--region", type=int, nargs=2, default=(9, 51), metavar=("START_MB", "END_MB"),
                        help="a shorter stretch, for a trial")
    a = parser.parse_args()
    main(a.data, a.ref, a.processes, tuple(a.region), a.kinds)
