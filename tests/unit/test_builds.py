"""Build configuration and build/VCF consistency checking.

A real GATK callset labelled ``assembly=hg19`` was accepted silently under
``--build GRCh38``; the hemizygous estimator and the X denominator then used
GRCh38 facts on GRCh37 coordinates. These guard that

* GRCh37 is a selectable build (both UCSC ``chr``-prefixed and Ensembl/b37
  naming), and
* a header whose contig lengths disagree with the chosen build is flagged.
"""

from __future__ import annotations

from vcq.api import check_build
from vcq.config import BUILDS, GRCH38

HG19_CHR22 = 51_304_566
GRCH38_CHR22 = 50_818_468


def test_grch37_builds_are_available():
    assert "GRCh37" in BUILDS and "b37" in BUILDS


def test_grch37_knows_hg19_lengths_and_chr_names():
    grch37 = BUILDS["GRCh37"]
    assert grch37.x_chrom == "chrX"
    assert grch37.reference_lengths["chr22"] == HG19_CHR22


def test_b37_uses_unprefixed_names():
    b37 = BUILDS["b37"]
    assert b37.x_chrom == "X"
    assert b37.reference_lengths["22"] == HG19_CHR22


def test_mismatched_contig_length_is_flagged():
    """An hg19-length chr22 under GRCh38 should warn that --build may be wrong."""
    messages = check_build({"chr22": HG19_CHR22}, GRCH38)
    assert messages and any("chr22" in m for m in messages)


def test_matching_build_is_silent():
    assert check_build({"chr22": GRCH38_CHR22}, GRCH38) == []


def test_grch37_accepts_hg19_lengths_silently():
    assert check_build({"chr22": HG19_CHR22}, BUILDS["GRCh37"]) == []


def test_naming_mismatch_is_flagged():
    """b37-named contigs under GRCh38 (no name overlaps) should warn."""
    messages = check_build({"22": HG19_CHR22, "X": 155_270_560}, GRCH38)
    assert messages


def test_build_without_reference_lengths_never_warns():
    """The simulated build has no reference lengths, so nothing to check."""
    assert check_build({"chr1": 123}, BUILDS["sim"]) == []
