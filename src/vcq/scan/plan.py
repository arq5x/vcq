"""Pure window planning for the sampled compute modes.

A plan is a list of 1-based inclusive ``(contig, start, end)`` windows to
scan. The sketch and quick modes scan a seeded random subset; full mode scans
every window. The matching per-Mb denominator sums the scanned spans, so
sampled rates divide by the genome actually looked at (decision 0005).

Sampled windows are genome-only: they tile whole contigs, so an exome run
(``assay="exome"``) must use full mode and is measured over its capture
targets instead (:class:`vcq.scan.territory.Territory`).
"""

from __future__ import annotations

import math

import numpy as np

from vcq.config import GenomeConfig

Region = tuple[str, int, int]


def _resolved_length(contig: str, header_lengths: dict[str, int], genome: GenomeConfig) -> int:
    """Header length if present and positive, else the build's reference length."""
    return header_lengths.get(contig) or genome.reference_length(contig)


def _windows_of(contig: str, length: int, window: int) -> list[Region]:
    """Every 1-based inclusive window tiling ``contig``."""
    n = math.ceil(length / window)
    return [(contig, i * window + 1, min((i + 1) * window, length)) for i in range(n)]


def plan_windows(
    declared: list[str],
    header_lengths: dict[str, int],
    genome: GenomeConfig,
    mode: str,
    windows: int | None,
    window: int,
    seed: int,
    chroms: list[str] | None = None,
) -> list[Region]:
    """Plan which windows to scan.

    Parameters
    ----------
    declared
        Every contig named in the VCF header, in header order.
    header_lengths
        Contig lengths from the header (may omit contigs or lengths).
    genome
        Build, for excluded contigs and the reference-length fallback.
    mode
        ``"full"`` scans every window; ``"sketch"`` and ``"quick"`` sample.
    windows
        Window budget for sampled modes; ``None`` means "no cap" (full).
    window
        Window size in base pairs (``RunConfig.window``).
    seed
        Seed for window selection.
    chroms
        Restrict the plan to these contigs (``--chroms``); ``None`` plans
        every declared contig. Restricting here keeps sampled windows, the
        window total, and the per-Mb denominator on the same contigs.

    Returns
    -------
    list of (contig, start, end)
        1-based inclusive windows, grouped by contig in ``declared`` order.
    """
    candidates: list[Region] = []
    keep = set(chroms) if chroms is not None else None
    for contig in declared:
        if not genome.analyzed(contig) or (keep is not None and contig not in keep):
            continue
        length = _resolved_length(contig, header_lengths, genome)
        if length > 0:
            candidates.extend(_windows_of(contig, length, window))

    if mode == "full" or windows is None or windows >= len(candidates):
        return candidates

    rng = np.random.default_rng(seed)
    chosen = rng.choice(len(candidates), size=windows, replace=False)
    return [candidates[i] for i in sorted(chosen.tolist())]


def scanned_mb(regions: list[Region], genome: GenomeConfig) -> tuple[float, float]:
    """Autosomal and non-PAR X megabases over the scanned windows.

    X windows have their overlap with the pseudoautosomal regions removed, so
    the hemizygous denominator matches the sites the scan keeps.
    """
    autosome = x = 0
    for contig, start, end in regions:
        if not genome.analyzed(contig):
            continue
        span = end - start + 1
        if genome.is_x(contig):
            par = sum(max(0, min(end, pe) - max(start, ps) + 1) for ps, pe in genome.par)
            x += max(0, span - par)
        else:
            autosome += span
    return autosome / 1e6, x / 1e6


def block_mb(
    regions: list[Region], genome: GenomeConfig, block_size: int
) -> dict[tuple[str, int], tuple[float, float]]:
    """Scanned autosomal and non-PAR X megabases per bootstrap block.

    Each region is cut at block boundaries (block ``b`` of a contig spans
    ``b * block_size + 1`` to ``(b + 1) * block_size``), and each piece is
    measured as :func:`scanned_mb` measures it, so the values sum to
    ``scanned_mb(regions, genome)``.

    Parameters
    ----------
    regions
        1-based inclusive ``(contig, start, end)`` spans that were scanned.
    genome
        Build, for the X chromosome, its PAR spans, and excluded contigs.
    block_size
        Block length in base pairs.

    Returns
    -------
    dict
        Block key ``(contig, block index)`` to ``(autosome_mb, x_mb)``.
    """
    out: dict[tuple[str, int], tuple[float, float]] = {}
    for contig, start, end in regions:
        if not genome.analyzed(contig):
            continue
        for b in range((start - 1) // block_size, (end - 1) // block_size + 1):
            lo, hi = max(start, b * block_size + 1), min(end, (b + 1) * block_size)
            auto, x = scanned_mb([(contig, lo, hi)], genome)
            prev = out.get((contig, b), (0.0, 0.0))
            out[(contig, b)] = (prev[0] + auto, prev[1] + x)
    return out
