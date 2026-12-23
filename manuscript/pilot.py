"""Run vcq on one 1000 Genomes chromosome, with ancestry and relatedness from genome-wide sites.

    python manuscript/pilot.py DATA_DIR NAME CALLSET.bcf BUNDLE [--threads N]

vcq reads ancestry and relatedness from ~24,000 sites across the genome and
skips both when a run is restricted to one chromosome. Here they are read
from ``DATA_DIR/panel_sites.bcf`` (``fetch_panel_sites.sh``) instead of from
the callset. Nothing else in vcq is changed. Because this replaces one of
vcq's inputs, the report's record of the command does not mention it.

Writes the report to ``DATA_DIR/runs/NAME/``.
"""

from __future__ import annotations

import argparse
import os

import vcq
from vcq import api
from vcq.scan import reader


def write_inputs(data: str) -> tuple[str, str]:
    """The PED file and the groups table, from the project's own sample tables."""
    rows = [line.split() for line in open(os.path.join(data, "pedigree_info.txt"))][1:]
    ped, groups = os.path.join(data, "samples.ped"), os.path.join(data, "groups.tsv")
    with open(ped, "w") as out:
        for sample, father, mother, sex in rows:
            out.write(f"{sample}\t{sample}\t{father}\t{mother}\t{sex}\t-9\n")
    population = {f[1]: f for f in (line.split() for line in open(os.path.join(data, "population.txt")))}
    added = {f[9] for f in (line.rstrip("\n").split("\t") for line in open(os.path.join(data, "related.index")))
             if len(f) > 9 and not f[0].startswith("#")}
    with open(groups, "w") as out:
        out.write("sample\tsuperpopulation\tpopulation\tsequencing_round\tsex\n")
        for sample, _, _, sex in rows:
            f = population[sample]
            out.write(f"{sample}\t{f[6]}\t{f[5]}\t{'added_698' if sample in added else 'first_2504'}\t"
                      f"{'male' if sex == '1' else 'female'}\n")
    return ped, groups


def run(data: str, name: str, callset: str, bundle: str, threads: int = 8) -> vcq.RunResult:
    """One vcq run whose ancestry and relatedness come from the genome-wide sites."""
    ped, groups = write_inputs(data)
    sites = os.path.join(data, "panel_sites.bcf")
    if reader.sample_names(sites) != reader.sample_names(callset):
        raise ValueError("panel_sites.bcf and the callset list different samples, or in another order")
    original = api._relatedness_and_ancestry

    def genome_wide(vcf, samples, ped_path, genome, chroms):
        return original(sites, samples, ped_path, genome, None)

    api._relatedness_and_ancestry = genome_wide
    try:
        result = vcq.run(callset, pedigree=ped, groups=groups, bundle=bundle, threads=threads,
                         label=name, chroms=["chr22"])
    finally:
        api._relatedness_and_ancestry = original
    out = os.path.join(data, "runs", name)
    result.write(out)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("data")
    parser.add_argument("name")
    parser.add_argument("callset")
    parser.add_argument("bundle")
    parser.add_argument("--threads", type=int, default=8)
    a = parser.parse_args()
    for e in run(a.data, a.name, a.callset, a.bundle, a.threads).estimates:
        print(f"{a.name}\t{e.estimator}\t{e.quantity}\t{e.value:.4g}\t{e.low:.4g}\t{e.high:.4g}")
