"""Unit tests for the difficult-regions table (``vcq.difficult_table``)."""

from __future__ import annotations

from types import SimpleNamespace

import numpy as np
import pytest

from vcq.config import SIMULATED
from vcq.difficult_table import difficult_table, median_het_ab
from vcq.scan.ancestry import AncestryResult
from vcq.scan.counters import Counters
from vcq.scan.difficult import DifficultRegions, Region
from vcq.scan.tallies import RegionTallies
from vcq.scan.territory import Territory

N = 4
SAMPLES = ["a", "b", "c", "d"]
AB_BINS = 4
# chr1 and chr2, 1 Mb each; segdup takes 0.1 Mb of each, the locus 0.01 Mb inside chr1's.
TERRITORY = Territory.from_regions([("chr1", 1, 1_000_000), ("chr2", 1, 1_000_000)], SIMULATED)
SEGDUP = Region(
    "segdup",
    "segdup",
    "segdup",
    Territory.from_regions([("chr1", 100_001, 200_000), ("chr2", 1, 100_000)], SIMULATED),
)
LOCUS = Region("locus:L", "locus", "L (GENE)", Territory.from_regions([("chr1", 150_001, 160_000)], SIMULATED))
REGIONS = DifficultRegions(SIMULATED, (SEGDUP, LOCUS), ("test.bed",))
MAIN_MB = 1.8


def main_counters() -> Counters:
    """Main slice: 180 calls per person over 1.8 Mb, i.e. 100 per person per Mb."""
    c = Counters(n_samples=N, n_founders=N, n_trios=0, ab_bins=AB_BINS)
    c.het[:] = 120
    c.homalt[:] = 60
    return c


def tallies(filtered: int = 0, absent: int = 0) -> RegionTallies:
    """segdup: 40 calls per person (200 per Mb); the locus: 5 (500 per Mb)."""
    t = RegionTallies(2, N, AB_BINS)
    t.nonref[0], t.nonref[1] = 40, 5
    t.het[0], t.homalt[0] = 30, 10
    t.het[1], t.homalt[1] = 4, 1
    t.filtered[0], t.absent[0] = filtered, absent
    t.ti_tv[0] = (100, 50)
    t.het_ab[0] = (0, 10, 30, 0)
    t.main_ti_tv[:] = (200, 100)
    t.main_het_ab[:] = (0, 50, 10, 0)
    # Cohort totals per interval: chr1's segdup interval 120 calls (30 per person), chr2's 40.
    t.intervals = {(0, 0): np.array([10, 120, 0, 0]), (0, 1): np.array([5, 40, 0, 0]), (1, 0): np.array([2, 20, 0, 0])}
    t.bins = {
        (0, "chr1", 1): np.array([10, 120, 0, 0]),
        (0, "chr2", 0): np.array([5, 40, 0, 0]),
        (1, "chr1", 15): np.array([2, 20, 0, 0]),
    }
    return t


class FakeGnomad:
    """Expected non-reference genotypes per person by region, as ``GnomadProvider`` gives them."""

    groups = ("nfe", "afr")

    def __init__(self, filtered: bool = False):
        self.filtered = filtered

    def variant_lookup(self):
        return SimpleNamespace(has_filtered=self.filtered)

    def nonref_per_mb(self) -> float:
        return 100.0

    def nonref_by_region(self, group=None):
        scale = 2.0 if group == "afr" else 1.0
        return {
            "regions": {"segdup": 20 * scale, "locus:L": 1 * scale},
            "intervals": {("segdup", 0): 15 * scale, ("segdup", 1): 5 * scale, ("locus:L", 0): 1 * scale},
            "bins": {("segdup", "1", 1): 15 * scale, ("segdup", "2", 0): 5 * scale, ("locus:L", "1", 15): scale},
        }


def table(provider=None, t=None, ancestry=None):
    return difficult_table(main_counters(), t or tallies(), REGIONS, TERRITORY, SAMPLES, provider, ancestry)


def test_rows_compare_each_region_with_main():
    out = table()
    assert out["status"] == "on" and out["reference"] == "main slice"
    assert out["fingerprint"] == REGIONS.fingerprint() and out["sources"] == ["test.bed"]
    rows = {r["key"]: r for r in out["rows"]}
    assert [r["key"] for r in out["rows"]] == ["main", "segdup", "locus:L"]
    main, segdup, locus = rows["main"], rows["segdup"], rows["locus:L"]
    assert main["mb"] == pytest.approx(MAIN_MB) and main["doc"] is None
    assert main["calls_per_person_per_mb"] == pytest.approx(100)
    assert main["ratio"] == pytest.approx(1.0)
    assert segdup["mb"] == pytest.approx(0.2) and locus["mb"] == pytest.approx(0.01)
    assert segdup["calls_per_person_per_mb"] == pytest.approx(200)
    assert segdup["ratio"] == pytest.approx(2.0) and locus["ratio"] == pytest.approx(5.0)
    assert segdup["expected_per_person_per_mb"] is None and segdup["ratio_pass"] is None
    assert all(r["reference"] == "main slice" for r in out["rows"])
    assert segdup["titv"] == pytest.approx(2.0) and main["titv"] == pytest.approx(2.0)
    assert segdup["het_hom"] == pytest.approx(3.0) and main["het_hom"] == pytest.approx(2.0)
    assert segdup["median_het_ab"] == pytest.approx(0.625)  # third bin of four holds the median
    assert main["median_het_ab"] == pytest.approx(0.375)
    assert locus["median_het_ab"] is None  # no allele fractions
    assert segdup["doc"] == "docs/difficult-regions.md#sim-segdup"
    assert locus["doc"] == "docs/difficult-regions.md#sim-locus-l"
    # Per sample: each sample's region rate over its own main rate.
    assert out["samples"]["segdup"]["calls_per_mb"] == pytest.approx([200] * N)
    assert out["samples"]["segdup"]["ratio"] == pytest.approx([2.0] * N)


def test_rows_against_gnomad():
    out = table(FakeGnomad())
    assert out["reference"] == "gnomAD"
    rows = {r["key"]: r for r in out["rows"]}
    assert rows["main"]["expected_per_person_per_mb"] == pytest.approx(100)
    assert rows["main"]["ratio"] == pytest.approx(1.0)
    assert rows["segdup"]["expected_per_person_per_mb"] == pytest.approx(20 / 0.2)
    assert rows["segdup"]["ratio"] == pytest.approx(40 / 20)
    assert rows["locus:L"]["ratio"] == pytest.approx(5 / 1)
    assert rows["segdup"]["ratio_pass"] is None  # the bundle has no filtered keys
    assert rows["segdup"]["filtered"] is None and rows["segdup"]["absent"] is None


def test_doc_anchor_names_the_shipped_build():
    from vcq.config import BUILDS

    grch37 = DifficultRegions(BUILDS["b37"], (Region("locus:17q21.31", "locus", "x", LOCUS.intervals),), ("t",))
    t = RegionTallies(1, N, AB_BINS)
    out = difficult_table(main_counters(), t, grch37, TERRITORY, SAMPLES, None, None)
    assert out["rows"][1]["doc"] == "docs/difficult-regions.md#grch37-locus-17q21-31"


def test_ratio_pass_leaves_out_filtered_and_absent():
    out = table(FakeGnomad(filtered=True), tallies(filtered=10, absent=10))
    segdup = next(r for r in out["rows"] if r["key"] == "segdup")
    assert segdup["ratio"] == pytest.approx(2.0)
    assert segdup["ratio_pass"] == pytest.approx((40 - 20) / 20)
    assert segdup["filtered"] == pytest.approx(0.25) and segdup["absent"] == pytest.approx(0.25)


def test_samples_compare_with_their_own_group():
    ancestry = AncestryResult(status="ok", samples=tuple(SAMPLES), label=("EUR", "AFR", "AMR", "EUR"))
    out = table(FakeGnomad(), ancestry=ancestry)
    # AFR maps to gnomAD's afr (twice nfe's expectation here); AMR is not in the bundle: the mix.
    assert out["samples"]["segdup"]["ratio"] == pytest.approx([2.0, 1.0, 2.0, 2.0])
    segdup = next(r for r in out["rows"] if r["key"] == "segdup")
    assert segdup["ratio"] == pytest.approx(2.0)  # the row is against the run's mix


def test_intervals_rank_by_excess():
    t = tallies()
    # chr2's interval: 60 calls, 15 per person against 5 expected (3x); chr1's 30 against 15 (2x).
    t.intervals[(0, 1)] = np.array([5, 60, 30, 0])
    out = table(FakeGnomad(filtered=True), t)
    segdup = out["intervals"]["segdup"]
    assert [(i["chrom"], i["start"], i["end"]) for i in segdup] == [("chr2", 0, 100_000), ("chr1", 100_000, 200_000)]
    assert [i["ratio"] for i in segdup] == pytest.approx([3.0, 2.0])
    assert segdup[0]["calls_per_person"] == pytest.approx(15) and segdup[0]["expected_per_person"] == pytest.approx(5)
    assert segdup[0]["filtered"] == pytest.approx(0.5) and segdup[0]["absent"] == pytest.approx(0)
    # Without gnomAD: calls per person per Mb against the main slice's 100.
    plain = table(t=t)["intervals"]["segdup"]
    assert [(i["chrom"], i["ratio"]) for i in plain] == [("chr1", 3.0), ("chr2", 1.5)]
    assert plain[0]["expected_per_person"] is None
    bins = table(FakeGnomad(), t)["bins"]
    assert [(b["chrom"], b["start"], b["end"]) for b in bins["locus:L"]] == [("chr1", 150_000, 160_000)]
    assert bins["locus:L"][0]["ratio"] == pytest.approx(5.0)
    assert [(b["chrom"], b["start"]) for b in bins["segdup"]] == [("chr1", 100_000), ("chr2", 0)]


def test_median_het_ab():
    assert median_het_ab(np.array([0, 0, 0, 0])) is None
    assert median_het_ab(np.array([0, 1, 0, 0])) == pytest.approx(0.375)
    assert median_het_ab(np.array([1, 0, 0, 1])) == pytest.approx(0.125)


def test_intervals_without_expectation_sort_last():
    class NoChr1(FakeGnomad):
        def nonref_by_region(self, group=None):
            out = super().nonref_by_region(group)
            out["intervals"][("segdup", 0)] = 0.0  # gnomAD expects nothing in chr1's interval
            return out

    segdup = table(NoChr1())["intervals"]["segdup"]
    assert [(i["chrom"], i["ratio"]) for i in segdup] == [("chr2", 2.0), ("chr1", None)]
