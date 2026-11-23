"""The scan layer: one pass over the VCF, producing mergeable counters."""

from __future__ import annotations

from dataclasses import dataclass
from multiprocessing import Pool

from vcq.config import RunConfig
from vcq.scan import reader
from vcq.scan.counters import Accumulator, ControlSet, Counters
from vcq.scan.sketch import Pedigree

__all__ = ["ScanResult", "scan"]


@dataclass
class ScanResult:
    """Counters plus the contig lengths needed to turn counts into rates."""

    counters: Counters
    contigs: dict[str, int]


def _scan_region(args: tuple) -> Counters:
    path, region, pedigree, config, controls = args
    acc = Accumulator(pedigree, config, controls)
    for site in reader.iter_sites(path, region):
        acc.add(site)
    return acc.counters


def scan(
    path: str,
    pedigree: Pedigree,
    config: RunConfig,
    controls: ControlSet | None = None,
) -> ScanResult:
    """Read ``path`` once and return its counters.

    With ``config.threads > 1`` and an indexed VCF, each contig is scanned in
    its own process and the results are merged. Because counters are sums,
    the parallel result is identical to the serial one (this is tested).
    """
    contigs = {
        name: length
        for name, length in reader.contig_lengths(path).items()
        if name not in config.genome.excluded
    }
    if config.threads > 1 and reader.has_index(path) and contigs:
        jobs = [(path, name, pedigree, config, controls) for name in contigs]
        with Pool(min(config.threads, len(jobs))) as pool:
            parts = pool.map(_scan_region, jobs)
        counters = parts[0]
        for part in parts[1:]:
            counters.merge(part)
    else:
        counters = _scan_region((path, None, pedigree, config, controls))
    return ScanResult(counters=counters, contigs=contigs)
