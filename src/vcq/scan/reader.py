"""The only module that reads VCF files.

Everything downstream works on :class:`Site` records, so replacing cyvcf2
with a faster reader means changing this file and nothing else
(see docs/decisions/0001-single-reader.md).
"""

from __future__ import annotations

import os
from collections.abc import Iterator
from dataclasses import dataclass

import numpy as np
from cyvcf2 import VCF

#: Genotype codes used throughout vcq.
HOM_REF, HET, HOM_ALT, MISSING = 0, 1, 2, -1


@dataclass(frozen=True, slots=True)
class Site:
    """One biallelic variant site across all samples.

    Attributes
    ----------
    chrom, pos, ref, alt
        Site coordinates and alleles (``pos`` is 1-based).
    is_snv, is_transition
        Variant class flags.
    gt
        ``int8`` array, one entry per sample: 0 hom-ref, 1 het, 2 hom-alt,
        -1 missing.
    ad_ref, ad_alt
        ``int32`` read depths per sample, or ``None`` if the VCF has no AD.
    """

    chrom: str
    pos: int
    ref: str
    alt: str
    is_snv: bool
    is_transition: bool
    gt: np.ndarray
    ad_ref: np.ndarray | None
    ad_alt: np.ndarray | None


def sample_names(path: str) -> list[str]:
    """Sample names in file order."""
    vcf = VCF(path)
    names = list(vcf.samples)
    vcf.close()
    return names


def contig_lengths(path: str) -> dict[str, int]:
    """Contig name to length, from the VCF header.

    Contigs whose header declares no length (FreeBayes writes bare
    ``##contig=<ID=chr22>``) are dropped rather than recorded as length
    zero, so a partially annotated header keeps the lengths it does have.
    """
    vcf = VCF(path)
    try:
        lengths = {name: length for name, length in zip(vcf.seqnames, vcf.seqlens) if length and length > 0}
    except (AttributeError, ValueError):  # header without contig lengths at all
        lengths = {}
    vcf.close()
    return lengths


def contig_names(path: str) -> list[str]:
    """Every contig declared in the VCF header, in header order.

    Unlike :func:`contig_lengths`, this keeps contigs whose header line has no
    length, so the planner can still fall back to the build's reference length.
    """
    vcf = VCF(path)
    try:
        names = list(vcf.seqnames)
    except (AttributeError, ValueError):
        names = []
    vcf.close()
    return names


def header_lines(path: str) -> list[str]:
    """The ``##`` meta-information lines of the header, without the column line.

    Used to spot which tool wrote the file (``##bcftools_mergeCommand``,
    ``##GATKCommandLine``, GLnexus), one clue to joint versus merged input.
    """
    vcf = VCF(path)
    lines = [line for line in vcf.raw_header.splitlines() if line.startswith("##")]
    vcf.close()
    return lines


def has_index(path: str) -> bool:
    """True if a tabix or CSI index sits next to ``path``."""
    return os.path.exists(path + ".tbi") or os.path.exists(path + ".csi")


def iter_sites(path: str, region: str | None = None) -> Iterator[Site | None]:
    """Yield a :class:`Site` per biallelic record, or ``None`` for skipped ones.

    Multi-allelic records are yielded as ``None`` so callers can count them.
    Splitting them (``bcftools norm -m-``) before running vcq is recommended.

    Parameters
    ----------
    path
        VCF or BCF path. Region queries need an index.
    region
        Optional region string such as ``"chr1"`` or ``"chr1:1-1000000"``.
        With a ``start-end`` span, only records whose POS lies inside it are
        yielded, so a record spanning two adjacent windows is counted once.
    """
    vcf = VCF(path, gts012=True)
    has_ad = vcf.contains("AD")
    records = vcf(region) if region else vcf
    # The index query returns every record that overlaps the span, including
    # deletions that start in the previous window; keep only those starting here.
    start = int(region.rsplit(":", 1)[1].split("-")[0]) if region and ":" in region else None
    for v in records:
        if start is not None and v.POS < start:
            continue
        if len(v.ALT) != 1:
            yield None
            continue
        gt = v.gt_types.astype(np.int8)  # 0, 1, 2, 3 (3 = unknown)
        gt[gt == 3] = MISSING
        yield Site(
            chrom=v.CHROM,
            pos=v.POS,
            ref=v.REF,
            alt=v.ALT[0],
            is_snv=v.is_snp,
            is_transition=bool(v.is_transition),
            gt=gt,
            ad_ref=v.gt_ref_depths if has_ad else None,
            ad_alt=v.gt_alt_depths if has_ad else None,
        )
    vcf.close()
