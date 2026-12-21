"""The scan layer: one pass over the VCF, producing mergeable counters."""

from __future__ import annotations

from dataclasses import dataclass
from multiprocessing import Pool
from multiprocessing.sharedctypes import RawArray

from vcq.config import RunConfig
from vcq.progress import SILENT, Progress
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


#: Sites between progress reports from a scan job.
PROGRESS_EVERY = 4096

# Per-process progress state. ``_DONE[job]`` holds the bp a job has passed;
# in worker processes it is shared memory the parent reads (set by
# ``_init_worker``); in a serial scan ``_REPORT`` redraws after each update.
_DONE = None
_REPORT = None


def _init_worker(done) -> None:
    global _DONE, _REPORT
    _DONE, _REPORT = done, None


def _region_start(region: str | None) -> int:
    """First bp of ``"contig"`` (1) or ``"contig:start-end"`` (start)."""
    if region and ":" in region:
        return int(region.rsplit(":", 1)[1].split("-")[0])
    return 1


def _note(job: int, done_bp: int) -> None:
    if _DONE is not None:
        _DONE[job] = done_bp
        if _REPORT is not None:
            _REPORT()


def _scan_region(args: tuple) -> Part:
    path, region, pedigree, config, controls, job = args
    acc = Accumulator(pedigree, config, controls)
    start = _region_start(region)
    for n, site in enumerate(reader.iter_sites(path, region), 1):
        acc.add(site)
        if site is not None and n % PROGRESS_EVERY == 0:
            _note(job, site.pos - start + 1)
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


def _scan_contigs(path, pedigree, config, controls, keep, offsets):
    """Single pass that keeps only sites on the contigs in ``keep``.

    ``offsets`` maps each contig to the bp before it, in header order, for
    progress through a file read without its index.
    """
    acc = Accumulator(pedigree, config, controls)
    for n, site in enumerate(reader.iter_sites(path), 1):
        if site is not None and n % PROGRESS_EVERY == 0 and site.chrom in offsets:
            _note(0, offsets[site.chrom] + site.pos)
        if site is not None and site.chrom not in keep:
            continue
        acc.add(site)
    return _parts(acc)


def _scan_selected(path, pedigree, config, controls, selected, offsets):
    """Single pass that keeps only sites inside the selected windows."""
    acc = Accumulator(pedigree, config, controls)
    for n, site in enumerate(reader.iter_sites(path), 1):
        if site is not None and n % PROGRESS_EVERY == 0 and site.chrom in offsets:
            _note(0, offsets[site.chrom] + site.pos)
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
    progress: Progress = SILENT,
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

    ``progress`` gets a bar over the bp the scan covers, fed every
    :data:`PROGRESS_EVERY` sites from each job's position.
    """
    lengths = reader.contig_lengths(path)
    contigs = {
        name: length
        for name, length in lengths.items()
        if config.genome.analyzed(name) and (chroms is None or name in chroms)
    }
    indexed = reader.has_index(path)
    if regions is not None:
        if indexed:
            return _combine(_run_jobs(path, regions, _region_sizes(regions), pedigree, config, controls,
                                      config.threads, progress), contigs)
        offsets, total = _offsets(contigs)
        part = _run_serial(_scan_selected, (path, pedigree, config, controls, _selected(regions, config.window),
                                            offsets), total, progress)
        return _combine([part], contigs)

    if chroms is not None:
        if indexed:
            # Contigs without records still yield one (empty) part to merge.
            with_records = reader.contigs_with_records(path, chroms) or chroms[:1]
            sizes = [lengths.get(name, 0) for name in with_records]
            return _combine(_run_jobs(path, with_records, sizes, pedigree, config, controls,
                                      config.threads, progress), contigs)
        offsets, total = _offsets(contigs)
        part = _run_serial(_scan_contigs, (path, pedigree, config, controls, set(chroms), offsets), total, progress)
        return _combine([part], contigs)

    # One job per contig with records: a GRCh38 header's empty alt and decoy
    # contigs would otherwise each cost a job (a file open and index load).
    parallel = config.threads > 1 and indexed and contigs
    with_records = reader.contigs_with_records(path, list(contigs)) if parallel else []
    if len(with_records) > 1:
        sizes = [lengths.get(name, 0) for name in with_records]
        return _combine(_run_jobs(path, with_records, sizes, pedigree, config, controls,
                                  config.threads, progress), contigs)
    # A single job over the whole file: progress by position through the header's contigs.
    offsets, total = _offsets(contigs)
    part = _run_serial(_scan_all, (path, pedigree, config, controls, offsets), total, progress)
    return _combine([part], contigs)


def _scan_all(path, pedigree, config, controls, offsets):
    """Single pass over every record (one job, or a file without its index)."""
    acc = Accumulator(pedigree, config, controls)
    for n, site in enumerate(reader.iter_sites(path), 1):
        acc.add(site)
        if site is not None and n % PROGRESS_EVERY == 0 and site.chrom in offsets:
            _note(0, offsets[site.chrom] + site.pos)
    return _parts(acc)


def _offsets(lengths: dict[str, int]) -> tuple[dict[str, int], int]:
    """Each contig's start in a genome laid end to end in header order, and the total bp."""
    offsets, total = {}, 0
    for name, length in lengths.items():
        offsets[name] = total
        total += length or 0
    return offsets, total


def _region_sizes(regions: list[str]) -> list[int]:
    """Length in bp of each ``"contig:start-end"`` region."""
    sizes = []
    for region in regions:
        start, end = region.rsplit(":", 1)[1].split("-")
        sizes.append(int(end) - int(start) + 1)
    return sizes


def _bar(progress: Progress, done, sizes: list[int]) -> None:
    progress.update(sum(min(d, s) for d, s in zip(done, sizes)) / 1e6)


def _run_jobs(path, names, sizes, pedigree, config, controls, threads, progress) -> list[Part]:
    """Scan ``names`` (contigs or regions), in parallel when ``threads`` allows, showing progress."""
    global _DONE, _REPORT
    done = RawArray("q", len(names))
    progress.start_bar(sum(sizes) / 1e6)
    jobs = [(path, name, pedigree, config, controls, k) for k, name in enumerate(names)]
    if threads > 1 and len(jobs) > 1:
        with Pool(min(threads, len(jobs)), initializer=_init_worker, initargs=(done,)) as pool:
            pending = pool.map_async(_scan_region, jobs, chunksize=1)
            while not pending.ready():
                pending.wait(0.5)
                _bar(progress, done, sizes)
            parts = pending.get()
    else:
        _DONE, _REPORT = done, lambda: _bar(progress, done, sizes)
        try:
            parts = []
            for job, size in zip(jobs, sizes):
                parts.append(_scan_region(job))
                done[job[-1]] = size
        finally:
            _DONE, _REPORT = None, None
    progress.update(sum(sizes) / 1e6, final=True)
    return parts


def _run_serial(fn, args: tuple, total: int, progress: Progress) -> Part:
    """Run a single-pass scan ``fn(*args)`` in this process, showing progress."""
    global _DONE, _REPORT
    done = RawArray("q", 1)
    progress.start_bar(total / 1e6)
    _DONE, _REPORT = done, lambda: progress.update(done[0] / 1e6)
    try:
        part = fn(*args)
    finally:
        _DONE, _REPORT = None, None
    progress.update(total / 1e6, final=True)
    return part
