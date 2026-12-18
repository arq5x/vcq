"""Build the difficult-region BEDs vcq ships, from their published sources.

Writes ``src/vcq/data/difficult/{GRCh38,GRCh37}.bed.gz``, ``loci.tsv`` and
``README.md``. Every interval comes from a file listed in :data:`SOURCES`,
downloaded by URL and checked against its recorded SHA-256; no coordinate is
typed here. The same inputs give byte-identical outputs (gzip ``mtime`` 0).

Usage::

    python scripts/build_difficult_regions.py --cache /tmp/vcq-difficult-sources

Categories and their sources:

- ``segdup``: GIAB genome stratifications v3.6, ``<build>_segdups.bed.gz``.
- ``false_dup``: GIAB v3.6 false and collapsed duplications of the
  reference (GRCh38: both copies of each false duplication, the collapsed
  duplications and the CMRG falsely duplicated genes; GRCh37: the CMRG
  falsely duplicated genes, the only such file GIAB gives for GRCh37).
- ``centromere``: GRCh38, the GRC's ``CEN`` regions; GRCh37, the UCSC hg19
  gap table's ``centromere`` rows. Extended by :data:`FLANK` each side.
- ``telomere``: UCSC gap table ``telomere`` rows, extended by :data:`FLANK`.
- named loci: the GRC's alternate-locus or patch region where the GRC has
  one, else the GENCODE span of the locus's genes extended to the GIAB
  segmental duplications that overlap it (see :data:`LOCI`).

The PAR is not written: vcq takes it from the build's ``GenomeConfig``.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import io
import sys
import urllib.request
from dataclasses import dataclass
from pathlib import Path

GIAB = "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/genome-stratifications/v3.6"
GENCODE = "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50"
GRC_REGIONS = "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405"

#: Bases added on each side of centromere and telomere intervals, clipped to
#: the chromosome. Sequence next to a telomere or centromere is subtelomeric
#: or pericentromeric repeat, where short reads map poorly.
FLANK = 100_000

BUILDS = ("GRCh38", "GRCh37")
CONTIGS = tuple(str(i) for i in range(1, 23)) + ("X",)
OUT = Path(__file__).resolve().parent.parent / "src" / "vcq" / "data" / "difficult"


@dataclass(frozen=True)
class Source:
    """One downloaded input file.

    Parameters
    ----------
    url
        Download URL.
    sha256
        SHA-256 hex digest of the downloaded bytes.
    what
        One line for the README.
    """

    url: str
    sha256: str
    what: str

    @property
    def filename(self) -> str:
        return self.url.rsplit("/", 1)[1]


SOURCES: dict[str, Source] = {
    "segdup_GRCh38": Source(
        f"{GIAB}/GRCh38@all/SegmentalDuplications/GRCh38_segdups.bed.gz",
        "09ac029a7d0d681a9f0ed6581a6bc10fc708a834bc3f91c46a9bef504f6055c5",
        "GIAB v3.6 segmental duplications (UCSC genomicSuperDups merged within 100 bp)",
    ),
    "segdup_GRCh37": Source(
        f"{GIAB}/GRCh37@all/SegmentalDuplications/GRCh37_segdups.bed.gz",
        "59a73c1381e066c51b742cd8213f018888318371a5d9389651bd671912cd79be",
        "GIAB v3.6 segmental duplications (UCSC genomicSuperDups merged within 100 bp)",
    ),
    "falsedup_incorrect_GRCh38": Source(
        f"{GIAB}/GRCh38@all/OtherDifficult/GRCh38_false_duplications_incorrect_copy.bed.gz",
        "d2de1abe40a76cb1d29dfa5ae4c0a9ae05f2301641721f4a78f6b72c3a0b5bcd",
        "GIAB v3.6 incorrect copy of each falsely duplicated region",
    ),
    "falsedup_correct_GRCh38": Source(
        f"{GIAB}/GRCh38@all/OtherDifficult/GRCh38_false_duplications_correct_copy.bed.gz",
        "44d07f373f6841a99fb85bd712e535e3e1364a033fd37cfd42e9e17988277717",
        "GIAB v3.6 correct copy of each falsely duplicated region",
    ),
    "collapsed_GRCh38": Source(
        f"{GIAB}/GRCh38@all/OtherDifficult/GRCh38_collapsed_duplication_FP_regions.bed.gz",
        "32b6f04e25afeb12078112a771f76e3f880f3a1d1bb2f454f60c5462644bf8af",
        "GIAB v3.6 collapsed duplications (clusters of CHM13 heterozygous calls)",
    ),
    "cmrg_falsedup_GRCh38": Source(
        f"{GIAB}/GRCh38@all/FunctionalTechnicallyDifficult/GRCh38_CMRGv1.00_falselyduplicatedgenes.bed.gz",
        "1e3707f3d2ef548a37ea1755d8d7130a2cb008e91c0040cd84b7c3b059beb8e6",
        "GIAB v3.6 CMRG v1.00 genes falsely duplicated in GRCh38",
    ),
    "cmrg_falsedup_GRCh37": Source(
        f"{GIAB}/GRCh37@all/FunctionalTechnicallyDifficult/GRCh37_CMRGv1.00_falselyduplicatedgenes.bed.gz",
        "cd9d497ea9138eeec928fedcb59f9d943e0ed9f71b15b3b3f1ffd62577da05e2",
        "GIAB v3.6 CMRG v1.00 genes falsely duplicated in GRCh37 (MRC1, part of CNR2)",
    ),
    "gap_GRCh38": Source(
        "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/gap.txt.gz",
        "c466135bf8553f007960b3bd7d747343d014143a0415c127d1452bbe484bf1c1",
        "UCSC hg38 gap table (telomere rows)",
    ),
    "gap_GRCh37": Source(
        "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/gap.txt.gz",
        "e51a7d7bef5953f742daa5d3404422ab70531492a0a738517debbd0b768ed0ec",
        "UCSC hg19 gap table (telomere and centromere rows)",
    ),
    "grc_GRCh38": Source(
        f"{GRC_REGIONS}/GCA_000001405.15_GRCh38/GCA_000001405.15_GRCh38_assembly_regions.txt",
        "6b91d2c7961a322936db8fd09b7fb4a9143a590882f28c0a628a4ef26897f6c7",
        "GRC region report for GRCh38 (alternate-locus and CEN regions)",
    ),
    "grc_GRCh37": Source(
        f"{GRC_REGIONS}/GCA_000001405.14_GRCh37.p13/GCA_000001405.14_GRCh37.p13_assembly_regions.txt",
        "4a474406b34f51773207a8b71464429f100708fd534adce9f74cb8e2c083e281",
        "GRC region report for GRCh37.p13 (alternate-locus and patch regions)",
    ),
    "gencode_GRCh38": Source(
        f"{GENCODE}/gencode.v50.basic.annotation.gtf.gz",
        "5b9ad9aa71f6ab5d55123c51f74723644a895bc0cbaa9cee8fbc11bb9dec0bf7",
        "GENCODE release 50 basic annotation, GRCh38 (gene coordinates)",
    ),
    "gencode_GRCh37": Source(
        f"{GENCODE}/GRCh37_mapping/gencode.v50lift37.basic.annotation.gtf.gz",
        "57e3c7c9fdeb25f53d39d0c71479d780859a3c4d74db08111e7e8163a63b2268",
        "GENCODE release 50 basic annotation lifted to GRCh37 (gene coordinates)",
    ),
}

FALSE_DUP = {
    "GRCh38": ("falsedup_incorrect_GRCh38", "falsedup_correct_GRCh38", "collapsed_GRCh38", "cmrg_falsedup_GRCh38"),
    "GRCh37": ("cmrg_falsedup_GRCh37",),
}


@dataclass(frozen=True)
class Locus:
    """A named locus and how its extent is found.

    Parameters
    ----------
    name
        Locus name (the BED name column; region key ``locus:<name>``).
    label
        Report label.
    genes
        Genes the extent must contain (GENCODE ``gene_name``).
    grc_region
        GRC region name in the region report, or ``None`` to use the gene
        span extended to overlapping segmental duplications.
    """

    name: str
    label: str
    genes: tuple[str, ...]
    grc_region: str | None


LOCI = (
    Locus("17q21.31", "17q21.31 (MAPT, KANSL1, LRRC37A)", ("MAPT", "KANSL1", "LRRC37A"), "MAPT"),
    Locus("5q13", "5q13 (SMN1, SMN2, NAIP, SERF1)", ("SMN1", "SMN2", "NAIP", "SERF1A", "SERF1B"), "SMA"),
    Locus("7p22", "7p22 (PMS2, PMS2CL)", ("PMS2", "PMS2CL"), None),
    Locus("22q13", "22q13 (CYP2D6, CYP2D7)", ("CYP2D6", "CYP2D7"), "CYP2D6"),
    Locus("1p36", "1p36 (RHD, RHCE)", ("RHD", "RHCE"), None),
    Locus("6p21.3", "6p21.3 (MHC)", ("HLA-A", "HLA-B", "HLA-C", "HLA-DRB1"), "MHC"),
)

Interval = tuple[str, int, int]  # core contig name, 0-based start, end (half-open)


def fetch(key: str, cache: Path) -> bytes:
    """Bytes of ``SOURCES[key]``, downloaded into ``cache`` once, SHA-256 checked."""
    src = SOURCES[key]
    path = cache / f"{key}.{src.filename}"  # hg19 and hg38 gap tables share a filename
    if not path.exists():
        print(f"downloading {src.url}", file=sys.stderr)
        tmp = path.with_suffix(path.suffix + ".part")
        with urllib.request.urlopen(src.url) as resp, open(tmp, "wb") as fh:
            while chunk := resp.read(1 << 20):
                fh.write(chunk)
        tmp.rename(path)
    data = path.read_bytes()
    digest = hashlib.sha256(data).hexdigest()
    if digest != src.sha256:
        sys.exit(f"{path}: SHA-256 {digest} does not match the recorded {src.sha256} for {src.url}")
    return data


def text_lines(data: bytes) -> list[str]:
    if data[:2] == b"\x1f\x8b":
        data = gzip.decompress(data)
    return data.decode().splitlines()


def core(contig: str) -> str:
    return contig[3:] if contig.startswith("chr") else contig


def read_bed(data: bytes) -> list[Interval]:
    out = []
    for line in text_lines(data):
        if not line or line.startswith(("#", "track", "browser")):
            continue
        cols = line.split("\t")
        if core(cols[0]) in CONTIGS:
            out.append((core(cols[0]), int(cols[1]), int(cols[2])))
    return out


def gap_rows(data: bytes, kind: str) -> list[Interval]:
    """UCSC gap table rows of type ``kind`` (columns: bin, chrom, start, end, ..., type)."""
    out = []
    for line in text_lines(data):
        cols = line.split("\t")
        if cols[7] == kind and core(cols[1]) in CONTIGS:
            out.append((core(cols[1]), int(cols[2]), int(cols[3])))
    return out


def grc_regions(data: bytes) -> dict[str, list[tuple[str, Interval]]]:
    """GRC region report: region name -> [(region type, interval)].

    The report's start and stop are 1-based inclusive; returned 0-based half-open.
    """
    out: dict[str, list[tuple[str, Interval]]] = {}
    for line in text_lines(data):
        if line.startswith("#") or not line.strip():
            continue
        name, chrom, start, stop, kind = line.split("\t")[:5]
        out.setdefault(name, []).append((kind, (core(chrom), int(start) - 1, int(stop))))
    return out


def gene_spans(data: bytes, names: set[str]) -> dict[str, Interval]:
    """GENCODE gene records for ``names``: gene_name -> 0-based half-open span."""
    out: dict[str, Interval] = {}
    with gzip.open(io.BytesIO(data), "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            cols = line.split("\t", 9)
            if cols[2] != "gene":
                continue
            attr = cols[8]
            i = attr.find('gene_name "')
            name = attr[i + 11 : attr.index('"', i + 11)]
            if name in names:
                if name in out:
                    sys.exit(f"GENCODE has more than one gene record named {name}")
                out[name] = (core(cols[0]), int(cols[3]) - 1, int(cols[4]))
    missing = names - out.keys()
    if missing:
        sys.exit(f"GENCODE has no gene named {sorted(missing)}")
    return out


def merge(intervals: list[Interval]) -> list[Interval]:
    """Sorted, with overlapping or touching intervals joined."""
    order = {c: i for i, c in enumerate(CONTIGS)}
    out: list[Interval] = []
    for chrom, start, end in sorted(intervals, key=lambda t: (order[t[0]], t[1], t[2])):
        if out and out[-1][0] == chrom and start <= out[-1][2]:
            out[-1] = (chrom, out[-1][1], max(out[-1][2], end))
        else:
            out.append((chrom, start, end))
    return out


def flank(intervals: list[Interval], lengths: dict[str, int]) -> list[Interval]:
    return [(c, max(0, s - FLANK), min(lengths[c], e + FLANK)) for c, s, e in intervals]


def locus_extent(
    locus: Locus, build: str, grc: dict, genes: dict[str, Interval], segdups: list[Interval]
) -> tuple[Interval, str]:
    """The locus's extent and the citation saying where it comes from."""
    grc_src = SOURCES[f"grc_{build}"]
    gencode = SOURCES[f"gencode_{build}"]
    if locus.grc_region is not None:
        rows = grc[locus.grc_region]
        kinds = {kind for kind, _ in rows}
        spans = {iv for _, iv in rows}
        if len(spans) != 1:
            sys.exit(f"GRC region {locus.grc_region} has several extents in {build}: {spans}")
        extent = spans.pop()
        citation = (
            f"GRC region {locus.grc_region} ({'/'.join(sorted(kinds))}), "
            f"https://www.ncbi.nlm.nih.gov/grc/human/regions/{locus.grc_region}; "
            f"{extent[0]}:{extent[1] + 1}-{extent[2]} (1-based, as in the report) from {grc_src.url}"
        )
    else:
        chroms = {genes[g][0] for g in locus.genes}
        if len(chroms) != 1:
            sys.exit(f"{locus.name}: genes on several contigs {chroms}")
        chrom = chroms.pop()
        start = min(genes[g][1] for g in locus.genes)
        end = max(genes[g][2] for g in locus.genes)
        span = (start, end)
        # GIAB segdups are already merged, so one pass reaches the fixed point.
        for c, s, e in segdups:
            if c == chrom and s < span[1] and e > span[0]:
                start, end = min(start, s), max(end, e)
        extent = (chrom, start, end)
        citation = (
            f"No GRC region; span of {', '.join(locus.genes)} in {gencode.url} "
            f"({chrom}:{span[0] + 1}-{span[1]}, 1-based), extended to the GIAB segmental duplications "
            f"overlapping that span in {SOURCES[f'segdup_{build}'].url}"
        )
    for g in locus.genes:
        c, s, e = genes[g]
        if not (c == extent[0] and extent[1] <= s and e <= extent[2]):
            sys.exit(f"{build} {locus.name}: gene {g} {c}:{s}-{e} is outside the extent {extent}")
    return extent, citation


def build_regions(build: str, cache: Path, lengths: dict[str, int]):
    """Category intervals and locus rows for one build."""
    segdups = merge(read_bed(fetch(f"segdup_{build}", cache)))
    false_dup = merge([iv for key in FALSE_DUP[build] for iv in read_bed(fetch(key, cache))])
    gap = fetch(f"gap_{build}", cache)
    grc = grc_regions(fetch(f"grc_{build}", cache))
    if build == "GRCh38":
        cen = [iv for kind_rows in grc.values() for kind, iv in kind_rows if kind == "CEN" and iv[0] in CONTIGS]
    else:
        cen = gap_rows(gap, "centromere")
    if {c for c, _, _ in cen} != set(CONTIGS):
        sys.exit(f"{build}: centromeres missing for {sorted(set(CONTIGS) - {c for c, _, _ in cen})}")
    categories = {
        "segdup": segdups,
        "false_dup": false_dup,
        "centromere": merge(flank(cen, lengths)),
        "telomere": merge(flank(gap_rows(gap, "telomere"), lengths)),
    }
    wanted = {g for locus in LOCI for g in locus.genes}
    genes = gene_spans(fetch(f"gencode_{build}", cache), wanted)
    loci = [(locus, *locus_extent(locus, build, grc, genes, segdups)) for locus in LOCI]
    return categories, loci


def chrom_name(build: str, c: str) -> str:
    return f"chr{c}" if build == "GRCh38" else c


def write_gz(path: Path, text: str) -> None:
    """Gzip with no name and mtime 0, so the bytes depend only on ``text``."""
    with open(path, "wb") as raw, gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0, compresslevel=9) as gz:
        gz.write(text.encode())


def bed_text(build: str, categories: dict[str, list[Interval]], loci) -> str:
    lines = [f"# vcq difficult regions, {build}; built by scripts/build_difficult_regions.py; see README.md"]
    for category, intervals in categories.items():
        lines += [f"{chrom_name(build, c)}\t{s}\t{e}\t{category}" for c, s, e in intervals]
    for locus, (c, s, e), _ in loci:
        lines.append(f"{chrom_name(build, c)}\t{s}\t{e}\tlocus\t{locus.name}\t{locus.label}")
    return "\n".join(lines) + "\n"


def mb(intervals: list[Interval]) -> float:
    return sum(e - s for _, s, e in intervals) / 1e6


def readme_text(summary: dict[str, dict[str, float]], sizes: dict[str, int]) -> str:
    used = sorted(
        {k for b in BUILDS for k in (f"segdup_{b}", f"gap_{b}", f"grc_{b}", f"gencode_{b}")}
        | {k for b in BUILDS for k in FALSE_DUP[b]}
    )
    rows = "\n".join(
        f"| `{SOURCES[k].filename}` | {SOURCES[k].what} | {SOURCES[k].url} | `{SOURCES[k].sha256}` |" for k in used
    )
    keys = list(summary["GRCh38"])
    table = "\n".join(f"| `{k}` | {summary['GRCh38'][k]:.2f} | {summary['GRCh37'][k]:.2f} |" for k in keys)
    return f"""# Shipped difficult regions

`GRCh38.bed.gz` and `GRCh37.bed.gz` are the difficult regions vcq sets aside
from its main estimates (see `vcq.scan.difficult`). They are generated by
`scripts/build_difficult_regions.py`; do not edit them by hand. Rerun the
script to rebuild them: it downloads each source below, checks its SHA-256
and writes byte-identical files from the same inputs.

Format: tab-separated BED, 0-based half-open, `chrom start end category
[name label]`. GRCh38 uses `chr1` names, GRCh37 `1`; vcq accepts either.
Only chromosomes 1-22 and X are written. Intervals are merged within each
category; categories overlap each other. The pseudoautosomal regions are not
in the files: vcq adds them from the build's configuration.

## Categories

- `segdup`: GIAB genome stratifications v3.6 segmental duplications.
- `false_dup`: false and collapsed duplications of the reference. GRCh38:
  GIAB v3.6 incorrect and correct copies of each false duplication (both,
  because reads from either copy are split between them), collapsed
  duplications, and the CMRG v1.00 falsely duplicated genes. GRCh37: GIAB
  v3.6 has only the CMRG v1.00 falsely duplicated genes (MRC1, part of CNR2)
  for GRCh37, so the category is small there.
- `centromere`: GRCh38, the GRC's `CEN` regions (the modelled
  alpha-satellite arrays) from the GRC region report; GRCh37, the UCSC hg19
  gap table's `centromere` rows. Each is extended by {FLANK:,} bp on each
  side (clipped to the chromosome) to take in pericentromeric sequence.
- `telomere`: the UCSC gap table's `telomere` rows (hg38 and hg19), each
  extended by {FLANK:,} bp on each side, clipped to the chromosome.
- `locus`: six named loci, each its whole structural extent. Each locus's
  extent and citation are in `loci.tsv` (0-based half-open). Where the GRC
  defines an alternate-locus or patch region for the locus (17q21.31: MAPT;
  5q13: SMA; 22q13: CYP2D6; 6p21.3: MHC) the extent is that region, taken
  from the GRC region report. 7p22 (PMS2, PMS2CL) and 1p36 (RHD, RHCE) have
  no GRC region; their extent is the span of the named genes in GENCODE
  release 50 (GRCh37: its GRCh37 lift), extended to the GIAB segmental
  duplications that overlap that span. The script checks that every named
  gene lies inside its locus.

Choices: GIAB stratifications v3.6 (the latest v3.x release, April 2025);
GENCODE release 50 (June 2026); centromere and telomere flank {FLANK:,} bp.

## Coverage (Mb)

| region | GRCh38 | GRCh37 |
| --- | --- | --- |
{table}

Compressed sizes: `GRCh38.bed.gz` {sizes["GRCh38"]:,} bytes, `GRCh37.bed.gz` {sizes["GRCh37"]:,} bytes.

## Sources

| file | what | URL | SHA-256 |
| --- | --- | --- | --- |
{rows}
"""


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--cache", type=Path, required=True, help="directory for downloaded sources")
    parser.add_argument("--out", type=Path, default=OUT, help=f"output directory (default {OUT})")
    args = parser.parse_args(argv)
    args.cache.mkdir(parents=True, exist_ok=True)
    args.out.mkdir(parents=True, exist_ok=True)

    from vcq.config import GRCH37_LENGTHS, GRCH38_LENGTHS

    all_lengths = {"GRCh38": GRCH38_LENGTHS, "GRCh37": GRCH37_LENGTHS}
    summary: dict[str, dict[str, float]] = {}
    sizes: dict[str, int] = {}
    tsv = ["build\tname\tlabel\tchrom\tstart\tend\tcitation"]
    for build in BUILDS:
        lengths = {core(c): n for c, n in all_lengths[build].items()}
        categories, loci = build_regions(build, args.cache, lengths)
        path = args.out / f"{build}.bed.gz"
        write_gz(path, bed_text(build, categories, loci))
        sizes[build] = path.stat().st_size
        summary[build] = {k: mb(v) for k, v in categories.items()}
        for locus, (c, s, e), citation in loci:
            summary[build][f"locus:{locus.name}"] = (e - s) / 1e6
            tsv.append(f"{build}\t{locus.name}\t{locus.label}\t{chrom_name(build, c)}\t{s}\t{e}\t{citation}")
    (args.out / "loci.tsv").write_text("\n".join(tsv) + "\n")
    (args.out / "README.md").write_text(readme_text(summary, sizes))
    for build in BUILDS:
        print(build, f"{sizes[build]:,} bytes", {k: round(v, 2) for k, v in summary[build].items()})


if __name__ == "__main__":
    main()
