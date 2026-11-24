"""The window planner is pure and seeded; the denominator sums scanned spans."""

from __future__ import annotations

import pytest

from vcq.config import GRCH38
from vcq.scan.plan import plan_windows, scanned_mb

WIN = 1_000_000


def _plan(mode, windows, seed=0, declared=None, header=None, genome=GRCH38):
    declared = declared if declared is not None else ["chr1", "chr2", "chrX"]
    header = header if header is not None else {"chr1": 5_000_000, "chr2": 3_000_000, "chrX": 4_000_000}
    return plan_windows(declared, header, genome, mode, windows, WIN, seed)


def test_full_mode_returns_every_window():
    regions = _plan("full", None)
    assert len(regions) == 12
    assert ("chr1", 1, 1_000_000) in regions
    assert ("chr1", 4_000_001, 5_000_000) in regions


def test_quick_mode_respects_budget():
    regions = _plan("quick", 4)
    assert len(regions) == 4


def test_budget_larger_than_genome_returns_all():
    regions = _plan("quick", 999)
    assert len(regions) == 12


def test_same_seed_is_deterministic():
    assert _plan("quick", 5, seed=7) == _plan("quick", 5, seed=7)


def test_different_seed_changes_selection():
    assert _plan("quick", 5, seed=1) != _plan("quick", 5, seed=2)


def test_reference_length_fallback_when_header_missing():
    regions = _plan("full", None, declared=["chr22"], header={})
    assert regions and all(c == "chr22" for c, _, _ in regions)
    assert len(regions) == 51  # ceil(50_818_468 / 1_000_000)


def test_excluded_contigs_are_never_planned():
    regions = _plan("full", None, declared=["chr1", "chrY", "chrM"], header={"chr1": 1_000_000})
    assert {c for c, _, _ in regions} == {"chr1"}


def test_scanned_mb_sums_spans_and_subtracts_par():
    autosome_mb, x_mb = scanned_mb([("chr1", 1, 1_000_000), ("chr2", 1, 2_000_000)], GRCH38)
    assert autosome_mb == pytest.approx(3.0)
    assert x_mb == 0.0


def test_scanned_mb_subtracts_par_overlap_on_x():
    (autosome_mb, x_mb) = scanned_mb([("chrX", 1, 3_000_000)], GRCH38)
    overlap = 2_781_479 - 10_001 + 1
    assert autosome_mb == 0.0
    assert x_mb == pytest.approx((3_000_000 - overlap) / 1e6)
