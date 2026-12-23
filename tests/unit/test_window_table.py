"""The per-window table: gnomAD's per-window expectation, else the median window (decision 0023)."""

from __future__ import annotations

from types import SimpleNamespace

import numpy as np
import pytest

from vcq.api import _window_table
from vcq.config import BUILDS, RunConfig
from vcq.expectations.known import KeyLookup, KnownVariants
from vcq.scan.territory import Territory

W = 100_000
GENOME = BUILDS["sim"]


def _counters(counts, filtered=None, absent=None):
    """``counts``: window key to non-reference genotypes; optional calls at filtered and absent variants."""
    filtered, absent = filtered or {}, absent or {}
    return SimpleNamespace(window_counts={k: np.array([5, v, filtered.get(k, 0), absent.get(k, 0)])
                                          for k, v in counts.items()})


class _Bundle:
    """A provider whose gnomAD expectation is ``per_window`` non-reference genotypes per person."""

    def __init__(self, per_window):
        self.per_window = per_window

    def nonref_by_window(self, window):
        return self.per_window if window == W else None


def test_exome_windows_divide_by_target_bases_and_need_5000_of_them():
    # Window 0 has 10,000 target bp, window 1 has 5,000, window 2 only 1,000.
    territory = Territory.from_regions(
        [("chr1", 1, 10_000), ("chr1", W + 1, W + 5_000), ("chr1", 2 * W + 1, 2 * W + 1_000)],
        GENOME, assay="exome",
    )
    c = _counters({("chr1", 0): 100, ("chr1", 1): 50, ("chr1", 2): 10})
    rows, reference = _window_table(c, RunConfig(genome=GENOME, window=W), None, territory)
    assert reference == "median window"
    assert [r["start"] for r in rows] == [0, W]  # the 1,000-bp window is left out
    assert [r["target_bp"] for r in rows] == [10_000, 5_000]
    assert [r["ratio"] for r in rows] == [1.0, 1.0]
    assert [r["flag"] for r in rows] == ["", ""]


def test_genome_windows_against_the_median():
    territory = Territory.from_regions([("chr1", 1, 3 * W)], GENOME)
    c = _counters({("chr1", 0): 100, ("chr1", 1): 10})
    rows, reference = _window_table(c, RunConfig(genome=GENOME, window=W), None, territory)
    assert reference == "median window"
    assert "target_bp" not in rows[0] and "expected_per_person" not in rows[0]
    assert [r["nonref_genotypes"] for r in rows] == [100, 10]


def test_windows_against_gnomad_use_calls_per_person():
    """A gene-dense window gnomAD also expects to be dense is not excess; a thinned one is dropout."""
    territory = Territory.from_regions([("chr1", 1, 3 * W)], GENOME)
    c = _counters({("chr1", 0): 400, ("chr1", 1): 40, ("chr1", 2): 10})  # 4 people
    bundle = _Bundle({("1", 0): 100.0, ("1", 1): 10.0, ("1", 2): 10.0})
    rows, reference = _window_table(c, RunConfig(genome=GENOME, window=W), bundle, territory, n_samples=4)
    assert reference == "gnomAD per window"
    assert [r["ratio"] for r in rows] == [1.0, 1.0, 0.25]
    assert [r["flag"] for r in rows] == ["", "", "dropout"]
    assert rows[0]["expected_per_person"] == 100.0 and rows[0]["observed_per_person"] == 100.0


def test_a_window_gnomad_expects_nothing_in_has_no_ratio():
    territory = Territory.from_regions([("chr1", 1, 2 * W)], GENOME)
    c = _counters({("chr1", 0): 40, ("chr1", 1): 40})
    rows, _ = _window_table(c, RunConfig(genome=GENOME, window=W), _Bundle({("1", 0): 10.0}), territory, n_samples=4)
    assert [r["ratio"] for r in rows] == [1.0, None]
    assert rows[1]["flag"] == ""


@pytest.mark.parametrize("why", ["sampled", "window", "old bundle"])
def test_falls_back_to_the_median(why):
    territory = Territory.from_regions([("chr1", 1, 2 * W)], GENOME)
    c = _counters({("chr1", 0): 40, ("chr1", 1): 20})
    bundle = _Bundle({("1", 0): 10.0, ("1", 1): 10.0}) if why != "old bundle" else SimpleNamespace()
    config = RunConfig(genome=GENOME, window=2 * W if why == "window" else W)
    rows, reference = _window_table(c, config, bundle, territory, n_samples=4, sampled=why == "sampled")
    assert reference == "median window"


#: A lookup that records filtered variants (and holds none).
NO_VARIANTS = KeyLookup(KnownVariants.from_keys([]), KnownVariants.from_keys([]))


def test_rows_give_shares_at_filtered_and_absent_variants():
    territory = Territory.from_regions([("chr1", 1, W)], GENOME)
    c = _counters({("chr1", 0): 40}, filtered={("chr1", 0): 10}, absent={("chr1", 0): 2})
    config = RunConfig(genome=GENOME, window=W, known=NO_VARIANTS)
    rows, _ = _window_table(c, config, None, territory)
    assert rows[0]["filtered"] == 0.25 and rows[0]["absent"] == 0.05
    rows, _ = _window_table(c, RunConfig(genome=GENOME, window=W), None, territory)
    assert "filtered" not in rows[0]


def test_windows_against_gnomad_also_give_a_ratio_and_flag_at_pass_variants():
    """gnomAD's expectation counts its PASS variants only, so calls at variants it
    filtered or lacks are left out of ``ratio_pass`` (decision 0025)."""
    territory = Territory.from_regions([("chr1", 1, 3 * W)], GENOME)
    # 4 people, 10 expected per person everywhere. Window 0 is excess only through
    # calls at filtered variants; window 1 hides a dropout behind absent ones; window 2 is plain.
    c = _counters({("chr1", 0): 80, ("chr1", 1): 28, ("chr1", 2): 40},
                  filtered={("chr1", 0): 40}, absent={("chr1", 1): 12})
    bundle = _Bundle({("1", 0): 10.0, ("1", 1): 10.0, ("1", 2): 10.0})
    config = RunConfig(genome=GENOME, window=W, known=NO_VARIANTS)
    rows, _ = _window_table(c, config, bundle, territory, n_samples=4)
    assert [r["ratio"] for r in rows] == [2.0, 0.7, 1.0]
    assert [r["flag"] for r in rows] == ["excess", "", ""]
    assert [r["ratio_pass"] for r in rows] == [1.0, 0.4, 1.0]
    assert [r["flag_pass"] for r in rows] == ["", "dropout", ""]
    # Without filtered keys there is no split, and against the median window no gnomAD expectation.
    rows, _ = _window_table(c, RunConfig(genome=GENOME, window=W), bundle, territory, n_samples=4)
    assert "ratio_pass" not in rows[0] and "flag_pass" not in rows[0]
    rows, _ = _window_table(c, config, None, territory)
    assert "ratio_pass" not in rows[0]


def _split(spans):
    """A run's config with difficult regions over ``spans``, and its main territory."""
    from vcq.scan.difficult import DifficultRegions, Region

    segdup = Territory.from_regions(spans, GENOME)
    regions = DifficultRegions(GENOME, (Region("segdup", "segdup", "segdup", segdup),), ("test",))
    main = Territory.from_regions([("chr1", 1, 3 * W)], GENOME).subtract(regions.union())
    return RunConfig(genome=GENOME, window=W, difficult=regions), main


def test_genome_windows_with_the_split_divide_by_main_bases_and_need_5000_of_them():
    # Window 0 is all main; window 1 keeps half its bases; window 2 keeps 1,000.
    config, main = _split([("chr1", W + 1, W + W // 2), ("chr1", 2 * W + 1, 3 * W - 1_000)])
    c = _counters({("chr1", 0): 100, ("chr1", 1): 50, ("chr1", 2): 10})
    rows, reference = _window_table(c, config, None, main)
    assert reference == "median window"
    assert [r["start"] for r in rows] == [0, W]  # the window with 1,000 main bases is left out
    assert [r["main_bp"] for r in rows] == [W, W // 2]
    assert [r["ratio"] for r in rows] == [1.0, 1.0]
    assert "target_bp" not in rows[0]


def test_exome_windows_with_the_split_keep_target_bp_as_main_target_bases():
    config, _ = _split([("chr1", 5_001, 10_000)])
    targets = Territory.from_regions([("chr1", 1, 10_000), ("chr1", W + 1, W + 8_000)], GENOME, assay="exome")
    main = targets.subtract(config.difficult.union())
    c = _counters({("chr1", 0): 50, ("chr1", 1): 80})
    rows, _ = _window_table(c, config, None, main)
    assert [r["target_bp"] for r in rows] == [5_000, 8_000]
    assert [r["ratio"] for r in rows] == [1.0, 1.0]


def test_a_window_with_no_records_is_dropout_when_gnomad_expects_calls():
    """A region removed from the VCF must show as a block, not vanish (decision 0037)."""
    territory = Territory.from_regions([("chr1", 1, 4 * W), ("chr2", 1, W)], GENOME)
    c = _counters({("chr1", 0): 400, ("chr1", 3): 400})  # 4 people; windows 1 and 2 have no record
    bundle = _Bundle({("1", 0): 100.0, ("1", 1): 90.0, ("1", 2): 0.1, ("1", 3): 100.0, ("2", 0): 100.0})
    rows, _ = _window_table(c, RunConfig(genome=GENOME, window=W), bundle, territory, n_samples=4)
    # Window 2 expects almost nothing (a gap), and chr2 was not in the VCF.
    assert [(r["chrom"], r["start"] // W, r["ratio"], r["flag"]) for r in rows] == [
        ("chr1", 0, 1.0, ""), ("chr1", 1, 0.0, "dropout"), ("chr1", 3, 1.0, "")]
    assert rows[1]["sites"] == 0 and rows[1]["expected_per_person"] == 90.0
    # Without gnomAD's expectation a gap and a loss look alike, so nothing is claimed.
    rows, _ = _window_table(c, RunConfig(genome=GENOME, window=W), None, territory, n_samples=4)
    assert [r["start"] // W for r in rows] == [0, 3]
