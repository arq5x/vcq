"""Measure scan throughput as the cohort grows.

Usage::

    python benchmarks/performance.py [out_dir]

Simulates cohorts of increasing size, times ``vcq.run`` with one and two
worker processes, and prints a Markdown table. Throughput is reported in
genotypes per second (sites times samples), the unit that should stay
roughly flat as cohorts grow.

These numbers come from small simulated chromosomes. Treat them as a
baseline for regressions, not as a forecast for whole genomes.
"""

from __future__ import annotations

import sys
import time

import vcq
from vcq.simulate import simulate


def main(out_dir: str = "data/perf") -> None:
    print("| Samples | Sites | Threads | Seconds | Sites/s | Genotypes/s |")
    print("| --- | --- | --- | --- | --- | --- |")
    for n in (100, 200, 400):
        manifest = simulate(f"{out_dir}/n{n}", n_unrelated=n, n_families=0, n_panel=10, n_autosomes=2,
                            chrom_length=2_000_000, n_controls=10, seed=3,
                            modes={"balanced": {"fp_per_mb": 8.0, "fn": 0.05}}, anomalies=False)
        path = manifest["modes"]["balanced"]["vcf"]
        for threads in (1, 2):
            start = time.time()
            r = vcq.run(path, build="sim", threads=threads)
            seconds = time.time() - start
            sites = r.meta["n_sites"]
            print(f"| {n} | {sites:,} | {threads} | {seconds:.1f} | {sites / seconds:,.0f} | "
                  f"{sites * n / seconds:,.0f} |")


if __name__ == "__main__":
    main(*sys.argv[1:2])
