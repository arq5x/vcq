"""Typed configuration for a vcq run.

Two small frozen dataclasses hold everything that varies between runs:

* :class:`GenomeConfig` describes the genome build (which chromosome is X and
  where its pseudoautosomal regions are).
* :class:`RunConfig` holds analysis settings (window size, frequency cutoffs).

Nothing else in the package hard-codes a chromosome name or a threshold.
"""

from __future__ import annotations

from dataclasses import dataclass, field


@dataclass(frozen=True)
class GenomeConfig:
    """Facts about a genome build that estimators need.

    Parameters
    ----------
    name
        Build label, for example ``"GRCh38"``.
    x_chrom
        Name of the X chromosome as it appears in the VCF.
    par
        Pseudoautosomal intervals on X as ``(start, end)`` in 1-based
        coordinates. Sites inside them are diploid in males and are excluded
        from the hemizygous estimator.
    excluded
        Contigs ignored entirely (for example Y and the mitochondrion in
        version 1).
    reference_lengths
        Reference contig lengths for the build, used only as a fallback when
        the VCF header declares no ``length`` for a scanned contig (FreeBayes
        and many merged VCFs omit it). Empty when the build has none.
    """

    name: str
    x_chrom: str = "chrX"
    par: tuple[tuple[int, int], ...] = ()
    excluded: tuple[str, ...] = ("chrY", "chrM", "Y", "MT")
    reference_lengths: dict[str, int] = field(default_factory=dict)

    def is_hemizygous_x(self, chrom: str, pos: int) -> bool:
        """True if ``chrom:pos`` is on X outside the pseudoautosomal regions."""
        if chrom != self.x_chrom:
            return False
        return not any(start <= pos <= end for start, end in self.par)


#: GRCh38 primary-assembly contig lengths (chr1-22, X, Y, M).
GRCH38_LENGTHS: dict[str, int] = {
    "chr1": 248_956_422, "chr2": 242_193_529, "chr3": 198_295_559,
    "chr4": 190_214_555, "chr5": 181_538_259, "chr6": 170_805_979,
    "chr7": 159_345_973, "chr8": 145_138_636, "chr9": 138_394_717,
    "chr10": 133_797_422, "chr11": 135_086_622, "chr12": 133_275_309,
    "chr13": 114_364_328, "chr14": 107_043_718, "chr15": 101_991_189,
    "chr16": 90_338_345, "chr17": 83_257_441, "chr18": 80_373_285,
    "chr19": 58_617_616, "chr20": 64_444_167, "chr21": 46_709_983,
    "chr22": 50_818_468, "chrX": 156_040_895, "chrY": 57_227_415,
    "chrM": 16_569,
}

GRCH38 = GenomeConfig(
    name="GRCh38",
    x_chrom="chrX",
    par=((10_001, 2_781_479), (155_701_383, 156_030_895)),
    reference_lengths=GRCH38_LENGTHS,
)

#: GRCh37 / hg19 primary-assembly lengths, UCSC ``chr``-prefixed names.
GRCH37_LENGTHS: dict[str, int] = {
    "chr1": 249_250_621, "chr2": 243_199_373, "chr3": 198_022_430,
    "chr4": 191_154_276, "chr5": 180_915_260, "chr6": 171_115_067,
    "chr7": 159_138_663, "chr8": 146_364_022, "chr9": 141_213_431,
    "chr10": 135_534_747, "chr11": 135_006_516, "chr12": 133_851_895,
    "chr13": 115_169_878, "chr14": 107_349_540, "chr15": 102_531_392,
    "chr16": 90_354_753, "chr17": 81_195_210, "chr18": 78_077_248,
    "chr19": 59_128_983, "chr20": 63_025_520, "chr21": 48_129_895,
    "chr22": 51_304_566, "chrX": 155_270_560, "chrY": 59_373_566,
    "chrM": 16_571,
}


def _unprefixed(lengths: dict[str, int]) -> dict[str, int]:
    """Ensembl/b37 names from UCSC names: drop ``chr``, and ``chrM`` -> ``MT``."""
    out: dict[str, int] = {}
    for name, length in lengths.items():
        if name == "chrM":
            out["MT"] = 16_569  # b37 uses the shorter rCRS mitochondrion
        else:
            out[name.removeprefix("chr")] = length
    return out


#: GRCh37 PAR on X (hg19 coordinates), shared by both naming conventions.
_GRCH37_PAR = ((60_001, 2_699_520), (154_931_044, 155_260_560))

GRCH37 = GenomeConfig(
    name="GRCh37",
    x_chrom="chrX",
    par=_GRCH37_PAR,
    reference_lengths=GRCH37_LENGTHS,
)

#: Same assembly as GRCh37 but with Ensembl/b37 contig names (``1``, ``X``).
B37 = GenomeConfig(
    name="b37",
    x_chrom="X",
    par=_GRCH37_PAR,
    reference_lengths=_unprefixed(GRCH37_LENGTHS),
)

#: Build used by ``vcq simulate``: small chromosomes, an X with no PAR.
SIMULATED = GenomeConfig(name="sim", x_chrom="chrX", par=())

BUILDS: dict[str, GenomeConfig] = {
    "GRCh38": GRCH38, "GRCh37": GRCH37, "b37": B37, "sim": SIMULATED,
}


@dataclass(frozen=True)
class RunConfig:
    """Analysis settings. Defaults are sensible; change them deliberately.

    Parameters
    ----------
    genome
        The genome build.
    window
        Window size in base pairs for the density track and the jackknife.
    common_af
        Founder allele frequency at or above which a site is "common".
        Common sites are the trusted reference class for several estimators.
    ab_bins
        Number of bins for allele-fraction histograms.
    threads
        Worker processes for the scan (one contig per worker).
    check_pedigree
        Check relatedness (KING-robust, at the reference sites) and
        ancestry before the scan, validating a supplied pedigree. When
        ``False`` the pedigree is trusted as given.
    input_type
        ``"joint"`` or ``"merged"`` (see :mod:`vcq.scan.input_type`). In
        merged input, a genotype with no evidence of being reference
        (``./.``, or ``0/0`` without read depth) is read as hom-ref for
        frequency classes and also kept as unknown for bounded counters.
    """

    genome: GenomeConfig = GRCH38
    window: int = 1_000_000
    common_af: float = 0.05
    ab_bins: int = 20
    threads: int = 1
    check_pedigree: bool = True
    input_type: str = "joint"
    extra: dict = field(default_factory=dict)
