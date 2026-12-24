"""Run vcq on some 1000 Genomes chromosomes (chr22 by default), with ancestry and relatedness from genome-wide sites.

    python manuscript/pilot.py DATA_DIR NAME CALLSET.bcf BUNDLE [--threads N] [--sites SITES.bcf]
        [--window BP] [--batch SAMPLES.txt] [--splits N] [--skip ESTIMATOR ...]
        [--chroms chr22 ...]

vcq reads ancestry and relatedness from ~24,000 sites across the genome and
skips both when a run is restricted to one chromosome. Here they are read
from ``DATA_DIR/panel_sites.bcf`` (``fetch_panel_sites.sh``) instead of from
the callset (``--sites`` names another file, for a subset of the samples).
``--batch`` lists the samples an experiment altered, and
adds a ``batch`` column to the groups table. ``--splits`` adds N columns that
each halve every superpopulation at random, for the null distribution of the
group tests, and ``--skip`` leaves estimators out.
Nothing else in vcq is changed. Because this replaces one of
vcq's inputs, the report's record of the command does not mention it.

Writes the report, and the pedigree and groups of the callset's samples, to
``DATA_DIR/runs/NAME/``.
"""

from __future__ import annotations

import argparse
import os
import random

import vcq
from vcq import api
from vcq.scan import reader


def write_inputs(data: str, out_dir: str, samples: list[str], batch: str | None = None,
                 splits: int = 0) -> tuple[str, str]:
    """The PED file and the groups table of ``samples``, from the project's own sample tables."""
    keep = set(samples)
    rows = [line.split() for line in open(os.path.join(data, "pedigree_info.txt"))][1:]
    rows = [row for row in rows if row[0] in keep]
    os.makedirs(out_dir, exist_ok=True)
    ped, groups = os.path.join(out_dir, "samples.ped"), os.path.join(out_dir, "groups.tsv")
    with open(ped, "w") as out:
        for sample, father, mother, sex in rows:
            out.write(f"{sample}\t{sample}\t{father}\t{mother}\t{sex}\t-9\n")
    population = {f[1]: f for f in (line.split() for line in open(os.path.join(data, "population.txt")))}
    added = {f[9] for f in (line.rstrip("\n").split("\t") for line in open(os.path.join(data, "related.index")))
             if len(f) > 9 and not f[0].startswith("#")}
    altered = set(open(batch).read().split()) if batch else set()
    halves: list[set[str]] = []
    for i in range(splits):
        rng = random.Random(1000 + i)
        half: set[str] = set()
        for g in sorted({population[row[0]][6] for row in rows}):
            members = sorted(row[0] for row in rows if population[row[0]][6] == g)
            half.update(rng.sample(members, len(members) // 2))
        halves.append(half)
    with open(groups, "w") as out:
        out.write("sample\tsuperpopulation\tpopulation\tsequencing_round\tsex" + ("\tbatch" if batch else "")
                  + "".join(f"\tsplit{i}" for i in range(splits)) + "\n")
        for sample, _, _, sex in rows:
            f = population[sample]
            out.write(f"{sample}\t{f[6]}\t{f[5]}\t{'added_698' if sample in added else 'first_2504'}\t"
                      f"{'male' if sex == '1' else 'female'}"
                      + (f"\t{'altered' if sample in altered else 'untouched'}" if batch else "")
                      + "".join("\tone" if sample in half else "\ttwo" for half in halves) + "\n")
    return ped, groups


def run(data: str, name: str, callset: str, bundle: str, threads: int = 8,
        sites: str | None = None, window: int = 1_000_000, batch: str | None = None,
        splits: int = 0, skip: tuple[str, ...] = (),
        chroms: tuple[str, ...] = ("chr22",)) -> vcq.RunResult:
    """One vcq run whose ancestry and relatedness come from the genome-wide sites."""
    out = os.path.join(data, "runs", name)
    ped, groups = write_inputs(data, out, reader.sample_names(callset), batch, splits)
    sites = sites or os.path.join(data, "panel_sites.bcf")
    if reader.sample_names(sites) != reader.sample_names(callset):
        raise ValueError("panel_sites.bcf and the callset list different samples, or in another order")
    original = api._relatedness_and_ancestry

    def genome_wide(vcf, samples, ped_path, genome, chroms):
        return original(sites, samples, ped_path, genome, None)

    api._relatedness_and_ancestry = genome_wide
    everything = api.all_estimators
    api.all_estimators = lambda: [e for e in everything() if e.name not in skip]
    try:
        result = vcq.run(callset, pedigree=ped, groups=groups, bundle=bundle, threads=threads,
                         label=name, chroms=list(chroms), window=window)
    finally:
        api._relatedness_and_ancestry = original
        api.all_estimators = everything
    result.write(out)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("data")
    parser.add_argument("name")
    parser.add_argument("callset")
    parser.add_argument("bundle")
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--sites", help="genome-wide panel sites (default DATA_DIR/panel_sites.bcf)")
    parser.add_argument("--window", type=int, default=1_000_000, help="window size in bp")
    parser.add_argument("--batch", help="file of the sample names an experiment altered")
    parser.add_argument("--splits", type=int, default=0, help="random halves to add to the groups table")
    parser.add_argument("--skip", nargs="*", default=[], help="estimators to leave out")
    parser.add_argument("--chroms", nargs="+", default=["chr22"], help="contigs to assess")
    a = parser.parse_args()
    for e in run(a.data, a.name, a.callset, a.bundle, a.threads, a.sites, a.window, a.batch,
                 a.splits, tuple(a.skip), tuple(a.chroms)).estimates:
        print(f"{a.name}\t{e.estimator}\t{e.quantity}\t{e.value:.4g}\t{e.low:.4g}\t{e.high:.4g}")
