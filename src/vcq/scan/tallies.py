"""Additive tallies per difficult region, collected beside the slice's counters.

The difficult slice has its own :class:`~vcq.scan.counters.Counters`; these
tallies break it down by region (category or named locus). Per-sample
arrays are kept per region only, and per-interval and per-bin tallies are
cohort totals, so memory stays bounded however many intervals a category
holds. Every field is a sum, so a parallel scan equals a serial one.
"""

from __future__ import annotations

from bisect import bisect_right
from dataclasses import dataclass, field

import numpy as np

from vcq.config import core_name
from vcq.scan.difficult import Region

#: Bin widths in bp: fine for a named locus, coarse for a whole category.
LOCUS_BIN, CATEGORY_BIN = 10_000, 100_000

#: Per core contig: interval starts, ends, and the flat index of its first interval.
FlatIndex = dict[str, tuple[list[int], list[int], int]]


def bin_width(region: Region) -> int:
    """Width in bp of the bins along ``region``: 10 kb for a named locus, else 100 kb."""
    return LOCUS_BIN if region.key.startswith("locus:") else CATEGORY_BIN


def flat_index(region: Region) -> FlatIndex:
    """Interval lookup for ``region``, numbering intervals across contigs.

    Flat indexes count the region's intervals in sorted core-contig order,
    then by position (the order of :func:`interval_spans`).
    """
    out: FlatIndex = {}
    offset = 0
    for core in sorted(region.intervals.intervals):
        iv = region.intervals.intervals[core]
        out[core] = (iv[:, 0].tolist(), iv[:, 1].tolist(), offset)
        offset += len(iv)
    return out


def lookup(index: FlatIndex, chrom: str, pos: int) -> int | None:
    """Flat index of the interval holding 1-based ``chrom:pos``, or ``None``."""
    entry = index.get(core_name(chrom))
    if entry is None:
        return None
    starts, ends, offset = entry
    i = bisect_right(starts, pos) - 1
    return offset + i if i >= 0 and pos <= ends[i] else None


def interval_of(regions: tuple[Region, ...], region_index: int, chrom: str, pos: int) -> int | None:
    """Flat index of the interval of ``regions[region_index]`` holding ``chrom:pos``.

    A one-off helper (tests use it): it rebuilds the region's index on every
    call. The scan builds each index once (:func:`flat_index`) and calls
    :func:`lookup`.

    Parameters
    ----------
    regions
        ``DifficultRegions.regions``.
    region_index
        Index into ``regions``.
    chrom, pos
        Contig as the VCF names it (with or without ``chr``), 1-based position.

    Returns
    -------
    int or None
        Index into :func:`interval_spans` of that region; ``None`` outside it.
    """
    return lookup(flat_index(regions[region_index]), chrom, pos)


def bundle_bin_key(regions: tuple[Region, ...], key: tuple[int, str, int]) -> tuple[str, str, int]:
    """A scan bin key as a bundle keys it.

    Parameters
    ----------
    regions
        ``DifficultRegions.regions``.
    key
        ``(region index, contig as in the VCF, bin)``, a key of
        :attr:`RegionTallies.bins`.

    Returns
    -------
    tuple
        ``(region key, core contig name, bin)``, a key of
        ``GnomadProvider.nonref_by_region()["bins"]``.
    """
    region_index, chrom, b = key
    return regions[region_index].key, core_name(chrom), b


def interval_spans(region: Region) -> list[tuple[str, int, int]]:
    """``(core contig, start, end)`` of each interval of ``region``, in flat-index order.

    Coordinates are 1-based inclusive; contigs carry no ``chr``.
    """
    return [
        (core, int(start), int(end))
        for core in sorted(region.intervals.intervals)
        for start, end in region.intervals.intervals[core]
    ]


@dataclass
class RegionTallies:
    """Calls in the difficult slice, broken down by region.

    A site in several regions (a named locus inside a segmental duplication)
    counts in each of them here, though only once in the slice's counters.
    Only autosomes and the PAR are tallied, as the bundle's region sums
    cover them (:meth:`vcq.expectations.gnomad.GnomadProvider.nonref_by_region`);
    hemizygous X sites in a region count in the slice's counters only.

    Attributes
    ----------
    nonref, het, homalt
        Shape ``(n_regions, n_samples)``: each sample's non-reference, het and
        hom-alt genotype calls in each region.
    filtered, absent
        Shape ``(n_regions, n_samples)``: those non-reference calls at
        variants gnomAD filtered (``RunConfig.known``, ``has_filtered``) and at
        variants gnomAD lacks (``RunConfig.known``); zero without them.
    ti_tv
        Shape ``(n_regions, 2)``: non-reference calls at SNV transitions and
        transversions, summed over samples.
    het_ab
        Shape ``(n_regions, ab_bins)``: allele-fraction histogram of het calls
        with read depth, summed over samples.
    main_ti_tv, main_het_ab
        Shapes ``(2,)`` and ``(ab_bins,)``: the same as ``ti_tv`` and
        ``het_ab`` for the main slice's sites (autosomes and PAR), so the
        main slice's Ti/Tv and allele fractions are read the same way as a
        region's.
    intervals
        ``(region, flat interval index)`` (:func:`interval_spans`) to
        ``[sites, non-reference calls, those at gnomAD-filtered variants,
        those at gnomAD-absent variants]``, cohort totals.
    bins
        ``(region, contig as in the VCF, bin)`` to the same four counts, with
        bin ``(pos - 1) // bin_width(region)``.
    """

    n_regions: int
    n_samples: int
    ab_bins: int
    nonref: np.ndarray = field(init=False)
    het: np.ndarray = field(init=False)
    homalt: np.ndarray = field(init=False)
    filtered: np.ndarray = field(init=False)
    absent: np.ndarray = field(init=False)
    ti_tv: np.ndarray = field(init=False)
    het_ab: np.ndarray = field(init=False)
    main_ti_tv: np.ndarray = field(init=False)
    main_het_ab: np.ndarray = field(init=False)
    intervals: dict[tuple[int, int], np.ndarray] = field(default_factory=dict)
    bins: dict[tuple[int, str, int], np.ndarray] = field(default_factory=dict)

    _PER_SAMPLE = ("nonref", "het", "homalt", "filtered", "absent")
    _ARRAYS = (*_PER_SAMPLE, "ti_tv", "het_ab", "main_ti_tv", "main_het_ab")
    _DICTS = ("intervals", "bins")

    def __post_init__(self) -> None:
        for name in self._PER_SAMPLE:
            setattr(self, name, np.zeros((self.n_regions, self.n_samples), dtype=np.int64))
        self.ti_tv = np.zeros((self.n_regions, 2), dtype=np.int64)
        self.het_ab = np.zeros((self.n_regions, self.ab_bins), dtype=np.int64)
        self.main_ti_tv = np.zeros(2, dtype=np.int64)
        self.main_het_ab = np.zeros(self.ab_bins, dtype=np.int64)

    def merge(self, other: RegionTallies) -> RegionTallies:
        """Add ``other`` into this object and return it."""
        for name in self._ARRAYS:
            getattr(self, name).__iadd__(getattr(other, name))
        for name in self._DICTS:
            store = getattr(self, name)
            for key, value in getattr(other, name).items():
                if key in store:
                    store[key] = store[key] + value
                else:
                    store[key] = value.copy()
        return self
