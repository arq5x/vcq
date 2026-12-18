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
    """b37 contigs under GRCh38 match by name without ``chr``, and their hg19 lengths still warn."""
    messages = check_build({"22": HG19_CHR22, "X": 155_270_560}, GRCH38)
    assert messages


def test_build_without_reference_lengths_never_warns():
    """The simulated build has no reference lengths, so nothing to check."""
    assert check_build({"chr1": 123}, BUILDS["sim"]) == []


# ------------------------------------------- only autosomes and X are analysed
def test_human_builds_analyse_autosomes_and_x_under_either_naming():
    for build in ("GRCh38", "GRCh37", "b37"):
        genome = BUILDS[build]
        for name in ("chr1", "1", "chr22", "22", "chrX", "X"):
            assert genome.analyzed(name), (build, name)
        for name in ("chrY", "Y", "chrM", "MT", "chrUn_KI270302v1", "chr1_KI270706v1_random",
                     "chr6_GL000250v2_alt", "chrEBV", "HLA-A*01:01:01:01", "hs37d5", "GL000192.1", "chr23"):
            assert not genome.analyzed(name), (build, name)


def test_x_and_its_par_are_found_under_either_naming():
    assert GRCH38.is_x("chrX") and GRCH38.is_x("X") and BUILDS["b37"].is_x("chrX")
    assert not GRCH38.is_x("chrXY") and not GRCH38.is_x("chr1")
    assert GRCH38.is_hemizygous_x("X", 50_000_000) and not GRCH38.is_hemizygous_x("X", 20_000)
    assert GRCH38.reference_length("22") == GRCH38_CHR22 == GRCH38.reference_length("chr22")


def test_unprefixed_grch38_contigs_are_silent():
    assert check_build({"22": GRCH38_CHR22}, GRCH38) == []


def test_simulated_build_keeps_every_contig_but_its_exclusions():
    sim = BUILDS["sim"]
    assert sim.analyzed("chr1") and sim.analyzed("chrUn_x") and not sim.analyzed("chrY")


def test_a_run_counts_only_autosomes_and_x(tmp_path):
    """Records on Y, M, an unplaced scaffold and EBV are not counted, and add nothing to the denominator."""
    import numpy as np

    import vcq
    from vcq.simulate import _write_vcf

    ref = GRCH38.reference_lengths
    contigs = {"chr1": ref["chr1"], "chrX": ref["chrX"], "chrY": ref["chrY"], "chrM": ref["chrM"],
               "chrUn_KI270302v1": 2_274, "chrEBV": 171_823}
    rng = np.random.default_rng(0)
    rows = []
    for chrom in contigs:
        for pos in range(100, min(contigs[chrom], 2_000), 50):
            g = rng.integers(0, 3, size=12).astype(np.int8)
            rows.append((chrom, pos, "A", "G", g, None, None))
    path = str(tmp_path / "x.vcf.gz")
    _write_vcf(path, [f"s{i}" for i in range(12)], contigs, rows, with_ad=False)
    # split=False: the records sit in chr1's telomere, which the shipped difficult regions set aside.
    result = vcq.run(path, build="GRCh38", peddy=False, split=False)
    per_contig = len(range(100, 2_000, 50))
    assert result.meta["n_sites"] == 2 * per_contig
    assert result.meta["autosome_mb"] == ref["chr1"] / 1e6
    assert set(result.chromosomes["names"]) <= {"chr1", "chrX"}
