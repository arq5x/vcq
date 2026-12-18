"""The scan layer: one pass over the VCF, producing mergeable counters."""

from __future__ import annotations

from dataclasses import dataclass
from multiprocessing import Pool

from vcq.config import RunConfig
from vcq.scan import reader
from vcq.scan.counters import Accumulator, ControlSet, Counters
from vcq.scan.sketch import Pedigree
from vcq.scan.tallies import RegionTallies

__all__ = ["ScanResult", "scan"]


@dataclass
class ScanResult:
    """Counters plus the contig lengths needed to turn counts into rates.

    Attributes
    ----------
    counters
        The main slice: every site outside the difficult regions (all sites
        when ``RunConfig.difficult`` is ``None``).
    contigs
        Analysed contig name to length in bp.
    difficult
        Counters of the sites inside any difficult region, or ``None``
        without ``RunConfig.difficult``.
    tallies
        The difficult slice broken down by region, or ``None`` likewise.
    """

    counters: Counters
    contigs: dict[str, int]
    difficult: Counters | None = None
    tallies: RegionTallies | None = None


Part = tuple[Counters, Counters | None, RegionTallies | None]


def _parts(acc: Accumulator) -> Part:
    return acc.counters, acc.difficult, acc.tallies


def _scan_region(args: tuple) -> Part:
    path, region, pedigree, config, controls = args
    acc = Accumulator(pedigree, config, controls)
    for site in reader.iter_sites(path, region):
        acc.add(site)
    return _parts(acc)


def _combine(parts: list[Part], contigs: dict[str, int]) -> ScanResult:
    """Merge scan parts into a result; every part is sums, so order does not matter."""
    counters, difficult, tallies = parts[0]
    for c, d, t in parts[1:]:
        counters.merge(c)
        if difficult is not None:
            difficult.merge(d)
            tallies.merge(t)
    return ScanResult(counters=counters, contigs=contigs, difficult=difficult, tallies=tallies)


def _selected(regions: list[str], window: int) -> set[tuple[str, int]]:
    """(contig, window-index) set from ``contig:start-end`` region strings."""
    out: set[tuple[str, int]] = set()
    for region in regions:
        contig, span = region.split(":")
        start = int(span.split("-")[0])
        out.add((contig, (start - 1) // window))
    return out


def _scan_contigs(path, pedigree, config, controls, keep):
    """Single pass that keeps only sites on the contigs in ``keep``."""
    acc = Accumulator(pedigree, config, controls)
    for site in reader.iter_sites(path):
        if site is not None and site.chrom not in keep:
            continue
        acc.add(site)
    return _parts(acc)


def _scan_selected(path, pedigree, config, controls, selected):
    """Single pass that keeps only sites inside the selected windows."""
    acc = Accumulator(pedigree, config, controls)
    for site in reader.iter_sites(path):
        if site is not None and (site.chrom, (site.pos - 1) // config.window) not in selected:
            continue
        acc.add(site)
    return _parts(acc)


def scan(
    path: str,
    pedigree: Pedigree,
    config: RunConfig,
    controls: ControlSet | None = None,
    regions: list[str] | None = None,
    chroms: list[str] | None = None,
) -> ScanResult:
    """Read ``path`` once and return its counters.

    With ``config.threads > 1`` and an indexed VCF, each contig is scanned in
    its own process and the results are merged. Because counters are sums,
    the parallel result is identical to the serial one (this is tested).

    With ``regions`` (a list of ``"contig:start-end"`` strings), only those
    windows are scanned: via the index when present, otherwise in a single
    pass that skips sites outside the selected windows (no decode saving).
    Without ``regions`` the whole file is scanned, as before.

    With ``chroms``, only those contigs are scanned and reported in
    ``ScanResult.contigs``; ``regions`` should then lie on them too.
    """
    contigs = {
        name: length
        for name, length in reader.contig_lengths(path).items()
        if config.genome.analyzed(name) and (chroms is None or name in chroms)
    }
    if regions is not None:
        if reader.has_index(path):
            jobs = [(path, r, pedigree, config, controls) for r in regions]
            if config.threads > 1 and len(jobs) > 1:
                with Pool(min(config.threads, len(jobs))) as pool:
                    parts = pool.map(_scan_region, jobs)
            else:
                parts = [_scan_region(job) for job in jobs]
        else:
            parts = [_scan_selected(path, pedigree, config, controls,
                                    _selected(regions, config.window))]
        return _combine(parts, contigs)

    if chroms is not None:
        if reader.has_index(path):
            # Contigs without records still yield one (empty) part to merge.
            with_records = reader.contigs_with_records(path, chroms) or chroms[:1]
            jobs = [(path, name, pedigree, config, controls) for name in with_records]
            if config.threads > 1 and len(jobs) > 1:
                with Pool(min(config.threads, len(jobs))) as pool:
                    parts = pool.map(_scan_region, jobs)
            else:
                parts = [_scan_region(job) for job in jobs]
        else:
            parts = [_scan_contigs(path, pedigree, config, controls, set(chroms))]
        return _combine(parts, contigs)

    # One job per contig with records: a GRCh38 header's empty alt and decoy
    # contigs would otherwise each cost a job (a file open and index load).
    parallel = config.threads > 1 and reader.has_index(path) and contigs
    with_records = reader.contigs_with_records(path, list(contigs)) if parallel else []
    if len(with_records) > 1:
        jobs = [(path, name, pedigree, config, controls) for name in with_records]
        with Pool(min(config.threads, len(jobs))) as pool:
            parts = pool.map(_scan_region, jobs)
    else:
        parts = [_scan_region((path, None, pedigree, config, controls))]
    return _combine(parts, contigs)
