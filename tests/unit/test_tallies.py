"""Unit tests for the per-region tallies of the difficult slice."""

from __future__ import annotations

from dataclasses import replace

import numpy as np

from vcq.config import SIMULATED, RunConfig
from vcq.scan.counters import Accumulator
from vcq.scan.difficult import DifficultRegions, Region
from vcq.scan.reader import Site
from vcq.scan.sketch import Pedigree
from vcq.scan.tallies import bin_width, bundle_bin_key, interval_of, interval_spans
from vcq.scan.territory import Territory

N = 3
PED = Pedigree(
    samples=("a", "b", "c"),
    founders=np.ones(N, dtype=bool),
    trios=np.zeros((0, 3), dtype=np.int64),
    sex=np.array([1, 2, 1], dtype=np.int8),
)


def region(key, spans):
    category = "locus" if key.startswith("locus:") else key
    return Region(key, category, key, Territory.from_regions(spans, SIMULATED))


SEGDUP = region("segdup", [("chr2", 50_001, 60_000), ("chr1", 1, 500_000), ("chr10", 7, 9)])
LOCUS = region("locus:MAPT", [("chr1", 95_001, 135_000)])
DIFFICULT = DifficultRegions(SIMULATED, (SEGDUP, LOCUS), ("test",))
CONFIG = RunConfig(genome=SIMULATED, ab_bins=4, difficult=DIFFICULT)


def site(chrom, pos, gt=(1, 2, 0)):
    gt = np.array(gt, dtype=np.int8)
    depth = np.full(N, 10, dtype=np.int32)
    return Site(chrom, pos, "A", "G", True, True, gt, depth - 5, np.full(N, 5, dtype=np.int32))


def tallies_of(stream):
    acc = Accumulator(PED, CONFIG)
    for s in stream:
        acc.add(s)
    return acc


def test_bin_width_is_10kb_for_loci_and_100kb_for_categories():
    assert bin_width(LOCUS) == 10_000
    assert bin_width(SEGDUP) == 100_000


def test_bins_are_10kb_for_loci_and_100kb_for_categories():
    # 100,000 and 100,001 straddle a category bin edge; 99,999 and 100,000 share
    # one 10-kb locus bin (index 9), 100,001 starts the next (index 10).
    t = tallies_of([site("chr1", 99_999), site("chr1", 100_000), site("chr1", 100_001)]).tallies
    assert {k: v.tolist() for k, v in t.bins.items() if k[0] == 0} == {
        (0, "chr1", 0): [2, 4, 0, 0],
        (0, "chr1", 1): [1, 2, 0, 0],
    }
    assert {k: v.tolist() for k, v in t.bins.items() if k[0] == 1} == {
        (1, "chr1", 9): [2, 4, 0, 0],
        (1, "chr1", 10): [1, 2, 0, 0],
    }


def test_interval_spans_follow_flat_index_order():
    # Sorted core-contig order ("1" < "10" < "2"), then position.
    assert interval_spans(SEGDUP) == [("1", 1, 500_000), ("10", 7, 9), ("2", 50_001, 60_000)]
    assert interval_spans(LOCUS) == [("1", 95_001, 135_000)]


def test_interval_of_maps_a_site_to_its_flat_index():
    regions = DIFFICULT.regions
    assert interval_of(regions, 0, "chr1", 1) == 0
    assert interval_of(regions, 0, "1", 500_000) == 0
    assert interval_of(regions, 0, "chr10", 8) == 1
    assert interval_of(regions, 0, "chr2", 50_001) == 2
    assert interval_of(regions, 0, "chr2", 50_000) is None
    assert interval_of(regions, 0, "chr3", 10) is None
    assert interval_of(regions, 1, "chr1", 95_000) is None
    for i, r in enumerate(regions):
        for flat, (core, start, end) in enumerate(interval_spans(r)):
            assert interval_of(regions, i, f"chr{core}", start) == flat
            assert interval_of(regions, i, core, end) == flat


def test_tallies_count_calls_per_region_and_interval():
    stream = [
        site("chr1", 100_000),
        site("chr1", 200_000, (1, 0, -1)),
        site("chr2", 55_000, (2, 2, 1)),
        site("chr2", 70_000),
    ]  # the last is in the main slice
    acc = tallies_of(stream)
    t = acc.tallies
    assert t.nonref.tolist() == [[3, 2, 1], [1, 1, 0]]
    assert t.het.tolist() == [[2, 0, 1], [1, 0, 0]]
    assert t.homalt.tolist() == [[1, 2, 0], [0, 1, 0]]
    assert t.ti_tv.tolist() == [[6, 0], [2, 0]]  # A>G is a transition
    assert t.het_ab.tolist() == [[0, 0, 3, 0], [0, 0, 1, 0]]  # AF 0.5 is bin 2 of 4
    assert {k: v.tolist() for k, v in t.intervals.items()} == {
        (0, 0): [2, 3, 0, 0],
        (0, 2): [1, 3, 0, 0],
        (1, 0): [1, 2, 0, 0],
    }
    assert acc.difficult.n_sites == 3 and acc.counters.n_sites == 1


def test_hemizygous_x_counts_in_the_slice_but_not_the_tallies():
    # The bundle's region sums leave out hemizygous X (gnomAD's AN does not count people there).
    x_region = region("user", [("chrX", 1, 1000)])
    config = replace(CONFIG, difficult=DifficultRegions(SIMULATED, (x_region,), ("test",)))
    acc = Accumulator(PED, config)
    acc.add(site("chrX", 500))
    assert acc.difficult.n_sites == 1
    assert acc.tallies.nonref.tolist() == [[0, 0, 0]]
    assert acc.tallies.intervals == {} and acc.tallies.bins == {}


def test_bundle_bin_key_names_the_region_and_core_contig():
    assert bundle_bin_key(DIFFICULT.regions, (1, "chr1", 9)) == ("locus:MAPT", "1", 9)
    assert bundle_bin_key(DIFFICULT.regions, (0, "2", 0)) == ("segdup", "2", 0)


def test_no_difficult_regions_means_no_split():
    acc = Accumulator(PED, replace(CONFIG, difficult=None))
    acc.add(site("chr1", 100_000))
    assert acc.difficult is None and acc.tallies is None
    assert acc.counters.n_sites == 1


def test_merge_covers_every_field():
    """A field missing from ``_ARRAYS`` or ``_DICTS`` would not merge, so a parallel scan would lose it."""
    from dataclasses import fields

    from vcq.scan.tallies import RegionTallies

    shape = {"n_regions", "n_samples", "ab_bins"}
    names = {f.name for f in fields(RegionTallies)} - shape
    assert set(RegionTallies._ARRAYS) | set(RegionTallies._DICTS) == names
    assert not set(RegionTallies._ARRAYS) & set(RegionTallies._DICTS)
