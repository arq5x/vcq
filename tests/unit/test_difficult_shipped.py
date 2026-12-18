"""The difficult-region BEDs vcq ships for GRCh37 and GRCh38.

Gene positions are inside the gene in GENCODE release 50 (GRCh38:
``gencode.v50.basic.annotation.gtf.gz``; GRCh37:
``gencode.v50lift37.basic.annotation.gtf.gz``), the release
``scripts/build_difficult_regions.py`` cites.
"""

import pytest

from vcq.config import BUILDS
from vcq.scan.difficult import DifficultRegions

LOCI = {"locus:17q21.31", "locus:5q13", "locus:7p22", "locus:22q13", "locus:1p36", "locus:6p21.3"}

# (locus key, gene, chrom, 1-based position inside the gene) per build.
GENES = {
    "GRCh38": [
        ("locus:17q21.31", "MAPT", "chr17", 45_960_000),  # MAPT 45,894,278-46,028,334
        ("locus:6p21.3", "HLA-A", "chr6", 29_943_000),  # HLA-A 29,941,260-29,949,606
        ("locus:5q13", "SMN1", "chr5", 70_940_000),  # SMN1 70,925,030-70,953,942
        ("locus:7p22", "PMS2", "chr7", 5_990_000),  # PMS2 5,970,925-6,009,130
        ("locus:7p22", "PMS2CL", "chr7", 6_740_000),  # PMS2CL 6,735,305-6,751,392
        ("locus:22q13", "CYP2D6", "chr22", 42_126_000),  # CYP2D6 42,120,962-42,131,727
        ("locus:1p36", "RHD", "chr1", 25_300_000),  # RHD 25,272,393-25,330,445
    ],
    "GRCh37": [
        ("locus:17q21.31", "MAPT", "17", 44_040_000),  # MAPT 43,971,644-44,105,700
        ("locus:6p21.3", "HLA-A", "6", 29_911_000),  # HLA-A 29,909,037-29,917,383
        ("locus:5q13", "SMN1", "5", 70_235_000),  # SMN1 70,220,857-70,249,769
        ("locus:7p22", "PMS2", "7", 6_030_000),  # PMS2 6,010,556-6,048,761
        ("locus:7p22", "PMS2CL", "7", 6_780_000),  # PMS2CL 6,774,936-6,791,023
        ("locus:22q13", "CYP2D6", "22", 42_522_000),  # CYP2D6 42,516,966-42,527,729
        ("locus:1p36", "RHD", "1", 25_620_000),  # RHD 25,598,884-25,656,936
    ],
}


def holds(d, key, chrom, pos):
    return any(d.regions[i].key == key for i in d.classify(chrom, pos))


@pytest.mark.parametrize("build", ["GRCh38", "GRCh37", "b37"])
def test_shipped_regions_have_every_category_and_locus(build):
    d = DifficultRegions.shipped(BUILDS[build])
    assert d is not None
    keys = {r.key for r in d.regions}
    assert {"segdup", "false_dup", "centromere", "telomere", "par"} <= keys
    assert LOCI <= keys
    assert all(r.intervals.total_bp() > 0 for r in d.regions)


@pytest.mark.parametrize("build,key,gene,chrom,pos", [(b, *row) for b, rows in GENES.items() for row in rows])
def test_loci_hold_their_genes(build, key, gene, chrom, pos):
    d = DifficultRegions.shipped(BUILDS[build])
    assert holds(d, key, chrom, pos), f"{gene} at {chrom}:{pos} not in {key}"


@pytest.mark.parametrize("build", ["GRCh38", "GRCh37"])
def test_loci_are_whole_structural_extents_not_genes(build):
    d = DifficultRegions.shipped(BUILDS[build])
    size = {r.key: r.intervals.total_bp() for r in d.regions}
    # The 17q21.31 inversion region with its flanking duplications is
    # over 1 Mb; the MAPT-KANSL1-LRRC37A gene span is under 0.5 Mb.
    assert size["locus:17q21.31"] > 1_000_000
    assert size["locus:6p21.3"] > 4_000_000


def test_grch38_false_dup_covers_the_chr21_artefact():
    # GIAB marks chr21:5,010,001-5,166,246 as the incorrect copy of a false duplication.
    d = DifficultRegions.shipped(BUILDS["GRCh38"])
    assert holds(d, "false_dup", "chr21", 5_100_000)


@pytest.mark.parametrize("build,chrom", [("GRCh38", "chr1"), ("GRCh37", "1")])
def test_telomere_covers_both_chromosome_ends(build, chrom):
    genome = BUILDS[build]
    d = DifficultRegions.shipped(genome)
    end = genome.reference_length(chrom)
    assert holds(d, "telomere", chrom, 1)
    assert holds(d, "telomere", chrom, end)
