"""The only module that reads VCF files.

Everything downstream works on :class:`Site` records, so replacing cyvcf2
with a faster reader means changing this file and nothing else
(see docs/decisions/0001-single-reader.md).
"""

from __future__ import annotations

import os
import warnings
from collections.abc import Iterator, Sequence
from dataclasses import dataclass, replace

import numpy as np
from cyvcf2 import VCF

#: Genotype codes used throughout vcq.
HOM_REF, HET, HOM_ALT, MISSING = 0, 1, 2, -1


#: cyvcf2 warns for every region query on a contig that is declared in the
#: header but has no records (a chr22-only file, a sampled window in a gap).
#: An empty region is an expected answer, not a problem, so it is silenced.
_EMPTY_REGION = "no intervals found"

#: htslib decompression threads per open file. On a 2,924-sample BCF two
#: threads cut read time by about a fifth and four did no better; each scan
#: worker process opens its own file, so this multiplies with ``--threads``.
DECODE_THREADS = 2


def _query(vcf: VCF, region: str):
    """Records in ``region``; cyvcf2 warns while iterating, so filter there."""
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message=_EMPTY_REGION)
        yield from vcf(region)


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
    shares_position
        True when another biallelic record has the same contig and POS: in
        practice, one allele of a multi-allelic record split by ``bcftools
        norm -m-``. Such alleles are often lengths of one repeat, and are
        counted apart in transmission (docs/estimators/transmission.md).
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
    shares_position: bool = False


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


def contigs_with_records(path: str, contigs: Sequence[str]) -> list[str]:
    """The contigs in ``contigs`` that hold at least one record, in the given order.

    Asks the index for one record per contig, in one open file. A GRCh38
    header can declare thousands of alt, decoy and HLA contigs with no
    records; scanning each in its own job costs a file open and an index
    load apiece. Needs an index (:func:`has_index`).
    """
    vcf = VCF(path)
    try:
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", message=_EMPTY_REGION)
            return [name for name in contigs if next(iter(vcf(name)), None) is not None]
    finally:
        vcf.close()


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
    vcf = VCF(path, gts012=True, threads=DECODE_THREADS)
    has_ad = vcf.contains("AD")
    records = _query(vcf, region) if region else vcf
    # The index query returns every record that overlaps the span, including
    # deletions that start in the previous window; keep only those starting here.
    start = int(region.rsplit(":", 1)[1].split("-")[0]) if region and ":" in region else None
    # One site is held back until the next record shows whether it shares its
    # position. Records of one POS fall in one region, so regions never split them.
    held: Site | None = None
    shared = False
    for v in records:
        if start is not None and v.POS < start:
            continue
        if len(v.ALT) != 1:
            yield None
            continue
        gt = v.gt_types.astype(np.int8)  # 0, 1, 2, 3 (3 = unknown)
        gt[gt == 3] = MISSING
        ad_ref, ad_alt = _depths(v) if has_ad else (None, None)
        site = Site(
            chrom=v.CHROM,
            pos=v.POS,
            ref=v.REF,
            alt=v.ALT[0],
            is_snv=v.is_snp,
            is_transition=bool(v.is_transition),
            gt=gt,
            ad_ref=ad_ref,
            ad_alt=ad_alt,
        )
        same = held is not None and held.chrom == site.chrom and held.pos == site.pos
        if held is not None:
            yield replace(held, shares_position=True) if (shared or same) else held
        held, shared = site, same
    if held is not None:
        yield replace(held, shares_position=True) if shared else held
    vcf.close()


def _depths(v) -> tuple[np.ndarray, np.ndarray]:
    """Reference and alternate AD per sample, ``-1`` where missing.

    Decodes AD once; ``gt_ref_depths`` and ``gt_alt_depths`` each decode it
    again, which was the largest single cost of reading a many-sample BCF.
    htslib's missing and end-of-vector values are below ``-1``, so clamping
    gives the values those properties return. A record without AD, or with
    an unexpected shape, falls back to them.
    """
    ad = v.format("AD")
    if ad is None or ad.ndim != 2 or ad.shape[1] < 2:
        return v.gt_ref_depths, v.gt_alt_depths
    ad = np.maximum(ad[:, :2], -1)
    return ad[:, 0], ad[:, 1]


def has_format(path: str, field: str) -> bool:
    """True if the header declares FORMAT ``field`` (for example ``"DP"``)."""
    vcf = VCF(path)
    try:
        return any(
            h.type == "FORMAT" and h.info().get("ID") == field for h in vcf.header_iter()
        )
    finally:
        vcf.close()


def genotypes_at(path: str, sites: list[str], min_depth: int = 0) -> tuple[np.ndarray, np.ndarray]:
    """Genotypes of every sample at a list of biallelic sites.

    Built for relatedness and reference-panel projection (ancestry): peddy's site lists are
    ~24,000 ``chrom:pos:ref:alt`` strings with unprefixed contig names, so a
    site matches a record on ``chrom`` or ``chr`` + ``chrom`` with the same
    position and alleles.

    Parameters
    ----------
    path
        VCF or BCF. With an index each site is a region query; without one
        the file is read once and filtered.
    sites
        ``"chrom:pos:ref:alt"`` strings.
    min_depth
        Genotypes with FORMAT/DP below this are read as missing (as peddy
        reads them). A missing DP, or a file without DP, keeps the genotype.

    Returns
    -------
    found, genotypes
        ``found``: bool, shape ``(len(sites),)``, the sites present as a
        biallelic record. ``genotypes``: ``int8``, shape
        ``(n_samples, found.sum())``, in site order, coded as peddy codes
        them: 0 hom-ref, 1 het, 2 hom-alt, 3 missing.
    """
    vcf = VCF(path, gts012=True)
    use_depth = min_depth > 0 and has_format(path, "DP")
    try:
        declared = set(vcf.seqnames)
    except (AttributeError, ValueError):
        declared = set()
    wanted: dict[tuple[str, int, str, str], int] = {}
    for i, site in enumerate(sites):
        chrom, pos, ref, alt = site.split(":")
        name = chrom if chrom in declared else f"chr{chrom}" if f"chr{chrom}" in declared else None
        if name is not None:
            wanted[(name, int(pos), ref, alt)] = i
    columns: dict[int, np.ndarray] = {}

    def take(v) -> None:
        if len(v.ALT) == 1:
            i = wanted.get((v.CHROM, v.POS, v.REF, v.ALT[0]))
            if i is not None and i not in columns:
                gt = v.gt_types.astype(np.int8)
                if use_depth:
                    depth = v.gt_depths
                    gt[(depth >= 0) & (depth < min_depth)] = 3
                columns[i] = gt

    try:
        if has_index(path):
            for chrom, pos, _, _ in wanted:
                for v in _query(vcf, f"{chrom}:{pos}-{pos}"):
                    take(v)
        else:
            for v in vcf:
                take(v)
    finally:
        vcf.close()
    found = np.zeros(len(sites), dtype=bool)
    found[list(columns)] = True
    order = np.flatnonzero(found)
    n = len(sample_names(path))
    genotypes = np.stack([columns[i] for i in order], axis=1) if len(order) else np.zeros((n, 0), np.int8)
    return found, genotypes


def gnomad_sites(
    path: str,
    groups: Sequence[str],
    regions: Sequence[str] | None = None,
    field_format: str = "{stat}_{group}",
    with_total: bool = True,
    filtered: bool = False,
) -> Iterator[dict]:
    """Yield ``{group: (AC, AN, nhomalt)}`` for biallelic PASS sites of a sites VCF.

    Feeds :func:`vcq.expectations.gnomad.build_provider`. Each site also
    carries ``"variant": (chrom, pos, ref, alt)``, so the bundle can record
    which variants the panel holds.

    Parameters
    ----------
    path
        A gnomAD sites VCF (or any VCF with per-group AC, AN and nhomalt).
    groups
        Group labels as they appear in INFO keys, for example ``["nfe", "afr"]``.
    regions
        Optional region strings (``"chr20:1-5000000"``); needs an index. A
        record is yielded only from the region its POS lies in, so one that
        overlaps two neighbouring regions is not counted twice.
    field_format
        How INFO keys are spelled. ``"{stat}_{group}"`` gives ``AC_nfe``; use
        ``"{stat}_joint_{group}"`` for the v4 joint release, or
        ``"{stat}_exomes_{group}"`` for its exome counts.
    with_total
        Also yield all-of-gnomAD counts under ``"total"``, which the novelty
        expectation needs. Their INFO keys are ``field_format`` with the
        group left out: ``AC``, ``AN``, ``nhomalt`` for the default, and
        ``AC_joint``, ``AN_joint``, ``nhomalt_joint`` for the joint release.
    filtered
        Also yield ``{"variant": ..., "filtered": True}`` for biallelic
        records that failed a filter but have carriers (all-of-gnomAD AC
        above zero). They mark variants gnomAD has seen, so a cohort's call
        there is not novel; they do not enter the expected spectrum.

    Notes
    -----
    Multiallelic records are skipped; split them first (``bcftools norm -m-``).
    Sites missing any requested field are skipped.
    """
    vcf = VCF(path)
    keys = {g: tuple(field_format.format(stat=s, group=g) for s in ("AC", "AN", "nhomalt")) for g in groups}
    if with_total:
        keys["total"] = tuple(total_field(field_format, s) for s in ("AC", "AN", "nhomalt"))
        missing = [k for k in keys["total"] if not vcf.contains(k)]
        if missing:
            vcf.close()
            raise ValueError(f"{path}: no INFO field {missing} for the all-of-gnomAD total; "
                             "check field_format, or pass with_total=False")
    ac_key = total_field(field_format, "AC")
    check_ac = vcf.contains(ac_key)
    records = _records_in(vcf, regions) if regions else vcf
    try:
        for record in records:
            if len(record.ALT) != 1:
                continue
            if record.FILTER is not None:
                if filtered and (not check_ac or (record.INFO.get(ac_key) or 0) > 0):
                    yield {"variant": (record.CHROM, record.POS, record.REF, record.ALT[0]), "filtered": True}
                continue
            site: dict = {}
            for group, (ac, an, hom) in keys.items():
                values = (record.INFO.get(ac), record.INFO.get(an), record.INFO.get(hom))
                if None in values:
                    break
                site[group] = tuple(int(v) for v in values)
            else:
                site["variant"] = (record.CHROM, record.POS, record.REF, record.ALT[0])
                yield site
    finally:
        vcf.close()


def total_field(field_format: str, stat: str) -> str:
    """The all-groups INFO key for ``stat``: ``field_format`` with the group left out.

    ``"{stat}_{group}"`` gives ``AC``; ``"{stat}_joint_{group}"`` gives ``AC_joint``.
    """
    name = field_format.format(stat=stat, group="")
    while "__" in name:
        name = name.replace("__", "_")
    return name.strip("_")


def _records_in(vcf, regions: Sequence[str]):
    """Records of each region whose POS lies in it (an index query also returns overlaps)."""
    for region in regions:
        start = int(region.rsplit(":", 1)[1].split("-")[0]) if ":" in region else None
        for record in _query(vcf, region):
            if start is None or record.POS >= start:
                yield record
