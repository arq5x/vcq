"""The scan layer: one pass over the VCF, producing mergeable counters."""

from __future__ import annotations

from dataclasses import dataclass
from multiprocessing import Pool

from vcq.config import RunConfig
from vcq.scan import reader
from vcq.scan.counters import Accumulator, BlockAccumulator, ControlSet, Counters, merge_blocks
from vcq.scan.sketch import Pedigree

__all__ = ["ScanResult", "scan"]


@dataclass
class ScanResult:
    """Counters plus the contig lengths needed to turn counts into rates.

    ``blocks`` holds per-block counters (block key to ``Counters``) when the
    scan was asked for them, for the comparison bootstrap; their merge is
    ``counters``.
    """

    counters: Counters
    contigs: dict[str, int]
    blocks: dict[tuple[str, int], Counters] | None = None


def _accumulator(pedigree, config, controls, block_size):
    if block_size is None:
        return Accumulator(pedigree, config, controls)
    return BlockAccumulator(pedigree, config, controls, block_size)


def _scan_region(args: tuple):
    path, region, pedigree, config, controls, block_size = args
    acc = _accumulator(pedigree, config, controls, block_size)
    for site in reader.iter_sites(path, region):
        acc.add(site)
    return acc.counters


def _combine(parts: list, pedigree: Pedigree, config: RunConfig):
    """Merge scan parts into ``(counters, blocks)``.

    Parts are ``Counters`` for a plain scan, or block dicts for a blocked
    scan, in which case the total is the sum of the blocks.
    """
    if not isinstance(parts[0], dict):
        counters = parts[0]
        for part in parts[1:]:
            counters.merge(part)
        return counters, None
    blocks: dict = {}
    for part in parts:
        merge_blocks(blocks, part)
    if not blocks:
        return Accumulator(pedigree, config).counters, blocks
    return Counters.weighted_sum(list(blocks.values()), [1] * len(blocks)), blocks


def _selected(regions: list[str], window: int) -> set[tuple[str, int]]:
    """(contig, window-index) set from ``contig:start-end`` region strings."""
    out: set[tuple[str, int]] = set()
    for region in regions:
        contig, span = region.split(":")
        start = int(span.split("-")[0])
        out.add((contig, (start - 1) // window))
    return out


def _scan_contigs(path, pedigree, config, controls, keep, block_size=None):
    """Single pass that keeps only sites on the contigs in ``keep``."""
    acc = _accumulator(pedigree, config, controls, block_size)
    for site in reader.iter_sites(path):
        if site is not None and site.chrom not in keep:
            continue
        acc.add(site)
    return acc.counters


def _scan_selected(path, pedigree, config, controls, selected, block_size=None):
    """Single pass that keeps only sites inside the selected windows."""
    acc = _accumulator(pedigree, config, controls, block_size)
    for site in reader.iter_sites(path):
        if site is not None and (site.chrom, (site.pos - 1) // config.window) not in selected:
            continue
        acc.add(site)
    return acc.counters


def scan(
    path: str,
    pedigree: Pedigree,
    config: RunConfig,
    controls: ControlSet | None = None,
    regions: list[str] | None = None,
    chroms: list[str] | None = None,
    block_size: int | None = None,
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

    With ``block_size`` (base pairs), the result also keeps one ``Counters``
    per genomic block, for the paired comparison bootstrap.
    """
    contigs = {
        name: length
        for name, length in reader.contig_lengths(path).items()
        if name not in config.genome.excluded and (chroms is None or name in chroms)
    }
    if regions is not None:
        if reader.has_index(path):
            jobs = [(path, r, pedigree, config, controls, block_size) for r in regions]
            if config.threads > 1 and len(jobs) > 1:
                with Pool(min(config.threads, len(jobs))) as pool:
                    parts = pool.map(_scan_region, jobs)
            else:
                parts = [_scan_region(job) for job in jobs]
        else:
            parts = [_scan_selected(path, pedigree, config, controls,
                                    _selected(regions, config.window), block_size)]
        counters, blocks = _combine(parts, pedigree, config)
        return ScanResult(counters=counters, contigs=contigs, blocks=blocks)

    if chroms is not None:
        if reader.has_index(path):
            # Contigs without records still yield one (empty) part to merge.
            with_records = reader.contigs_with_records(path, chroms) or chroms[:1]
            jobs = [(path, name, pedigree, config, controls, block_size) for name in with_records]
            if config.threads > 1 and len(jobs) > 1:
                with Pool(min(config.threads, len(jobs))) as pool:
                    parts = pool.map(_scan_region, jobs)
            else:
                parts = [_scan_region(job) for job in jobs]
        else:
            parts = [_scan_contigs(path, pedigree, config, controls, set(chroms), block_size)]
        counters, blocks = _combine(parts, pedigree, config)
        return ScanResult(counters=counters, contigs=contigs, blocks=blocks)

    # One job per contig with records: a GRCh38 header's empty alt and decoy
    # contigs would otherwise each cost a job (a file open and index load).
    parallel = config.threads > 1 and reader.has_index(path) and contigs
    with_records = reader.contigs_with_records(path, list(contigs)) if parallel else []
    if len(with_records) > 1:
        jobs = [(path, name, pedigree, config, controls, block_size) for name in with_records]
        with Pool(min(config.threads, len(jobs))) as pool:
            parts = pool.map(_scan_region, jobs)
    else:
        parts = [_scan_region((path, None, pedigree, config, controls, block_size))]
    counters, blocks = _combine(parts, pedigree, config)
    return ScanResult(counters=counters, contigs=contigs, blocks=blocks)
