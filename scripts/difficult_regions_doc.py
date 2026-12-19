"""Generate ``docs/difficult-regions.md`` from the shipped difficult regions.

The page is built from the same files the code loads
(``DifficultRegions.shipped``), so it cannot drift from the data. Anchors are
the ones a run emits as each region's ``doc`` link
(``vcq.difficult_table.doc_anchor``). Output is deterministic.

Usage: ``python scripts/difficult_regions_doc.py [OUT.md]`` (default
``docs/difficult-regions.md``).
"""

from __future__ import annotations

import csv
import sys
from importlib import resources
from pathlib import Path

from vcq.config import BUILDS
from vcq.difficult_table import doc_anchor
from vcq.scan.difficult import DifficultRegions, Region

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_OUT = ROOT / "docs" / "difficult-regions.md"
BUILD_NAMES = ("GRCh38", "GRCh37")
CONTIGS = [str(i) for i in range(1, 23)] + ["X"]

SCOPE = """\
vcq sets a few kinds of sequence aside from every estimate and reports them as
their own slice. Each section below is the target of a link in the report and
in `difficult_regions.tsv`. Regions overlap each other (a segmental
duplication can lie inside a named locus), and the main slice is whatever is
left after all of them are taken out.

<a id="why-regions-are-set-aside"></a>

## Why regions are set aside

Short reads from these regions map ambiguously, pile up from several copies of
the genome, or fail to map at all. Callers then report variants that are not
there, or miss ones that are, at rates unlike the rest of the genome. Mixed
into the main estimates, they would be read as the caller's error rate (or its
sensitivity) everywhere. vcq counts them apart so the main estimates describe
the sequence short reads handle well, and shows the set-aside calls against an
expectation of their own. How much of an exome each region removes depends on
the capture kit, so that is reported per run, not here.

## Inspecting a region

- `vcq regions [--build GRCh38] [--targets BED]` lists every region with its
  Mb; with `--targets`, how much of each lies in the exome.
- The report's "Which regions were set aside, and how does the caller do
  there?" section has one row per region, each linking to its section here.
  Clicking a row opens the detail view: its intervals ranked by excess calls,
  calls along its span, and each sample's ratio.
- A run's output directory holds `difficult_regions.tsv` (one row per
  region), `difficult_intervals.tsv` (every interval of every region in the
  run's territory) and `difficult_samples.tsv` (per-sample rates). With a
  gnomAD bundle that records variants, `novel_sites.tsv` lists novel variants
  in the regions too, after the main slice's, with `slice` `difficult`.
- `--difficult BED` adds regions of your own to the shipped ones (repeatable).
  Columns are tab-separated `chrom`, `start` (0-based), `end`, then an optional
  `category` (one of `segdup`, `false_dup`, `centromere`, `telomere`, `par`,
  `locus`, `user`; default `user`), an optional `name` and an optional `label`.
  Whitespace-separated lines are accepted too, `.` in a column means empty,
  the label defaults to the name, and gzip files are read. `--difficult` with
  `--no-difficult` is an error.
  A line with a `name` always becomes the named locus `locus:<name>`, whatever
  its category, and `label` is the text shown for it. `locus` without a name
  is an error. Contigs outside 1-22 and X are ignored.
- `--no-difficult` sets nothing aside: every estimate covers the whole
  territory.
"""

CATEGORY_TEXT = {
    "par": (
        "The X chromosome's pseudoautosomal regions, where X and Y recombine. "
        "Males are diploid there, so the hemizygous checks that work on the rest "
        "of X do not apply, and reads from X and Y can pool. vcq takes these "
        "intervals from its build configuration; they are not in the shipped BED.",
        "Defined by the build configuration (`vcq.config`), not by a data file.",
    ),
    "segdup": (
        "Segmental duplications: stretches of at least 1 kb that occur in two "
        "or more places with high identity. Reads from the copies are hard to "
        "tell apart, so alignments and calls drift between them.",
        "GIAB genome stratifications v3.6 segmental duplications (UCSC genomicSuperDups merged within 100 bp).",
    ),
    "false_dup": (
        "Sequence the reference gets wrong: falsely duplicated regions, where "
        "one real locus appears twice, and collapsed duplications, where "
        "several real copies appear once. Reads from either place are split "
        "between the copies or piled onto one.",
        None,
    ),
    "centromere": (
        "Centromeres and the pericentromeric sequence beside them: "
        "alpha-satellite arrays and other repeats that short reads cannot "
        "place. Each is extended by 100,000 bp on each side.",
        None,
    ),
    "telomere": (
        "Chromosome ends. They are repeat-rich, and the reference has gaps "
        "there. Each telomere gap is extended by 100,000 bp on each side, "
        "clipped to the chromosome.",
        "The UCSC gap table's `telomere` rows (hg38 and hg19).",
    ),
}

#: Per build: source and caveats of the categories that differ between builds.
BUILD_TEXT = {
    ("GRCh38", "false_dup"): (
        "GIAB v3.6 incorrect and correct copies of each false duplication "
        "(both, because reads from either copy are split between them), "
        "GIAB v3.6 collapsed duplications, and the CMRG v1.00 falsely "
        "duplicated genes.",
        "",
    ),
    ("GRCh37", "false_dup"): (
        "The CMRG v1.00 falsely duplicated genes (MRC1, part of CNR2) from "
        "GIAB v3.6, the only false-duplication set GIAB has for GRCh37.",
        "This category is small in GRCh37 because GIAB publishes little for it. "
        "It is not evidence that GRCh37 has fewer false duplications than GRCh38.",
    ),
    ("GRCh38", "centromere"): (
        "The GRC region report's `CEN` regions (the modelled alpha-satellite arrays), GRCh38.",
        "",
    ),
    ("GRCh37", "centromere"): (
        "The UCSC hg19 gap table's `centromere` rows.",
        "GRCh37 centromeres are N gaps, not modelled sequence, so the "
        "interval is mostly bases that carry no reads; the 100,000 bp "
        "flanks are where calls can fall.",
    ),
}

LOCUS_TEXT = {
    "17q21.31": (
        "MAPT, KANSL1 and LRRC37A lie in a region with a common 900 kb "
        "inversion, so people carry one of two haplotypes (H1 and H2) that "
        "rarely recombine with each other. Low-copy repeats flank it, and KANSL1 "
        "carries a partial-duplication polymorphism. "
        "Reads from the repeats map to more than one place."
    ),
    "5q13": (
        "SMN1 and SMN2 are nearly identical copies, and NAIP and SERF1 are "
        "duplicated too. Copy number varies between people, and gene "
        "conversion moves variants between the copies, so most reads "
        "cannot be assigned to one copy; only the few paralogous sites, "
        "including c.840C>T in exon 7, tell them apart."
    ),
    "7p22": (
        "PMS2 has a pseudogene, PMS2CL, whose sequence matches parts of PMS2 "
        "closely, and gene conversion exchanges sequence between them. Reads "
        "from the pseudogene map onto PMS2."
    ),
    "22q13": (
        "CYP2D6 and its pseudogene CYP2D7 (and CYP2D8P) are close in sequence. "
        "The region has deletions, duplications and CYP2D6/CYP2D7 hybrid "
        "genes. Reads often map ambiguously, and the hybrids (CYP2D6/CYP2D7) "
        "and copy-number changes are the main trouble."
    ),
    "1p36": (
        "RHD and RHCE are paralogs that are more than 90% identical, with gene "
        "conversion and a common whole-gene deletion of RHD. Reads from one "
        "map onto the other."
    ),
    "6p21.3": (
        "The major histocompatibility complex (HLA) is the most diverse part "
        "of the genome. Haplotypes differ from the reference by many variants "
        "and by whole genes, and reads that differ from the reference map "
        "poorly or to paralogous HLA genes."
    ),
}

LOCUS_CAVEAT = {
    "7p22": (
        "The extent is the span of PMS2 and PMS2CL, so it includes the genes "
        "that lie between them, extended to the segmental duplications that "
        "overlap it. It is larger than the two genes alone."
    ),
    "1p36": (
        "No GRC region exists for this locus; the extent is the span of RHD and "
        "RHCE, extended to the overlapping segmental duplications."
    ),
}


def _mb(bp: int) -> str:
    return f"{bp / 1e6:.3f}"


def _per_contig(region: Region) -> dict[str, int]:
    return {core: int((iv[:, 1] - iv[:, 0] + 1).sum()) for core, iv in region.intervals.intervals.items() if len(iv)}


def _n_intervals(region: Region) -> int:
    return sum(len(iv) for iv in region.intervals.intervals.values())


def _loci() -> dict[tuple[str, str], dict[str, str]]:
    path = resources.files("vcq").joinpath("data", "difficult", "loci.tsv")
    with path.open("r", encoding="utf-8", newline="") as fh:
        return {(r["build"], r["name"]): r for r in csv.DictReader(fh, delimiter="\t")}


def _anchor(build: str, key: str) -> str:
    return doc_anchor(build, key).split("#", 1)[1]


def _table(region: Region, build: str) -> list[str]:
    per = _per_contig(region)
    prefix = "chr" if build == "GRCh38" else ""
    lines = ["| contig | Mb |", "| --- | --- |"]
    lines += [f"| {prefix}{c} | {_mb(per[c])} |" for c in CONTIGS if c in per]
    return lines


def _section(build: str, region: Region, loci: dict) -> list[str]:
    key = region.key
    out = [f'<a id="{_anchor(build, key)}"></a>', ""]
    total = region.intervals.total_bp()
    n = _n_intervals(region)
    caveat = ""
    if region.category == "locus":
        name = key.split(":", 1)[1]
        row = loci[(build, name)]
        out += [f"### {row['label']}", ""]
        out += [LOCUS_TEXT[name], ""]
        caveat = LOCUS_CAVEAT.get(name, "")
        out += [
            "See [Why regions are set aside](#why-regions-are-set-aside). "
            "The whole extent is set aside, not just the paralogous genes.",
            "",
            f"**Source.** Extent: {row['citation']}.",
            "",
            f"**Total.** {_mb(total)} Mb in {n} interval{'s' if n != 1 else ''}.",
            "",
        ]
        out += _table(region, build)
        out += ["", "**Intervals** (1-based, inclusive):", ""]
        prefix = "chr" if build == "GRCh38" else ""
        for core in CONTIGS:
            for s, e in region.intervals.intervals.get(core, []):
                out.append(f"- `{prefix}{core}:{int(s)}-{int(e)}`")
    else:
        out += [f"### {key}", ""]
        text, source = CATEGORY_TEXT[key]
        text_b, caveat = BUILD_TEXT.get((build, key), (None, ""))
        out += [text, "", "See [Why regions are set aside](#why-regions-are-set-aside).", ""]
        out.append(f"**Source.** {text_b or source}")
        out += ["", f"**Total.** {_mb(total)} Mb in {n} interval{'s' if n != 1 else ''}."]
        if key == "par":
            prefix = "chr" if build == "GRCh38" else ""
            out += ["", "**Intervals** (1-based, inclusive):", ""]
            out += [f"- `{prefix}X:{int(a)}-{int(b)}`" for a, b in region.intervals.intervals["X"]]
            out.append("")
        else:
            out += [
                "",
                f"The intervals are not listed here: `vcq regions --build {build}` gives each region's size, and a "
                "run's `difficult_intervals.tsv` lists its intervals.",
                "",
            ]
        out += _table(region, build)
    if caveat:
        out += ["", f"**Caveat.** {caveat}"]
    return out + [""]


def render() -> str:
    lines = [
        "# Difficult regions",
        "",
        "<!-- Generated by scripts/difficult_regions_doc.py from the shipped regions. Do not edit by hand. -->",
        "",
        SCOPE,
        "Data sources, versions and checksums are in `src/vcq/data/difficult/README.md`. "
        "Mb figures are whole-contig (autosomes and X); a run reports the Mb inside its own territory.",
        "",
    ]
    loci = _loci()
    for build in BUILD_NAMES:
        regions = DifficultRegions.shipped(BUILDS[build])
        lines += [f"## {build}", ""]
        for region in regions.regions:
            lines += _section(build, region, loci)
    return "\n".join(lines).rstrip("\n") + "\n"


def main(argv: list[str]) -> None:
    out = Path(argv[1]) if len(argv) > 1 else DEFAULT_OUT
    out.write_text(render(), encoding="utf-8")


if __name__ == "__main__":
    main(sys.argv)
