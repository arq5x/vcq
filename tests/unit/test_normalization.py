"""Per-Mb normalization: the denominator is what was scanned, with a fallback.

These guard two real-data bugs found on a chr22-only GATK callset and a
FreeBayes callset whose header declares no contig lengths:

* the per-Mb denominator must be the contigs that actually produced sites,
  not every contig the header declares (otherwise a single-chromosome or
  exome callset is divided by the whole genome);
* a scanned contig whose length is missing from the header falls back to the
  build's reference length, so densities never divide by zero and become
  ``inf``.
"""

from __future__ import annotations

import math

import pytest

from vcq.api import _whole_contigs
from vcq.config import GRCH38
from vcq.scan.territory import Territory

# GRCh38 primary-assembly facts the fallback must know.
CHR22 = 50_818_468
CHRX = 156_040_895
X_PAR_SPAN = (2_781_479 - 10_001 + 1) + (156_030_895 - 155_701_383 + 1)


def test_counts_only_contigs_that_were_scanned():
    """A whole-genome header but a chr22-only scan gives chr22's length."""
    header = {"chr1": 249_250_621, "chr22": CHR22}
    autosome_mb, x_mb, unknown = _scanned_mb({"chr22"}, header, GRCH38)
    assert autosome_mb == pytest.approx(CHR22 / 1e6)
    assert x_mb == 0.0
    assert unknown == []


def test_falls_back_to_reference_length_when_header_has_none():
    """FreeBayes case: header declares no length, so use the build's."""
    autosome_mb, x_mb, unknown = _scanned_mb({"chr22"}, {}, GRCH38)
    assert autosome_mb == pytest.approx(CHR22 / 1e6)
    assert unknown == []


def test_unknown_contig_is_reported_and_contributes_nothing():
    """A scanned contig with no known length is named, not divided by."""
    autosome_mb, x_mb, unknown = _scanned_mb({"scaffold_42"}, {}, GRCH38)
    assert autosome_mb == 0.0
    assert unknown == ["scaffold_42"]


def _scanned_mb(scanned, header, genome):
    """Autosomal and X Mb of the whole-contig territory, and the unknown-length names."""
    spans, unknown = _whole_contigs(scanned, header, genome)
    territory = Territory.from_regions(spans, genome)
    return territory.autosome_mb, territory.x_mb, unknown


def test_whole_contigs_are_sorted_spans():
    spans, unknown = _whole_contigs({"chr22", "chr1", "scaffold_42"}, {"chr1": 100}, GRCH38)
    assert spans == [("chr1", 1, 100), ("chr22", 1, CHR22)]
    assert unknown == ["scaffold_42"]


def test_x_is_kept_out_of_the_autosome_length_and_par_is_subtracted():
    header = {"chrX": CHRX}
    autosome_mb, x_mb, unknown = _scanned_mb({"chrX"}, header, GRCH38)
    assert autosome_mb == 0.0
    assert x_mb == pytest.approx((CHRX - X_PAR_SPAN) / 1e6)


def test_result_is_always_finite():
    """No input combination may yield inf or nan."""
    autosome_mb, x_mb, unknown = _scanned_mb({"scaffold_42"}, {}, GRCH38)
    assert math.isfinite(autosome_mb) and math.isfinite(x_mb)
