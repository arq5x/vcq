"""Command-line interface. Parses arguments and calls :mod:`vcq.api`.

No analysis logic lives here. If a command needs new behaviour, add it to
the API first and expose it here second.
"""

from __future__ import annotations

import argparse
import os
import shlex
import sys

from vcq import __version__
from vcq.config import UsageError

BUNDLE_DESCRIPTION = """\
Build an expectations bundle: the carrier spectrum per Mb (and mean
non-reference genotypes per sample per Mb) that a reference panel of
unrelated people from the cohort's population shows. 'vcq run --bundle'
uses it for the spectrum and rarefaction estimators; without a bundle both are skipped.

The panel should be high quality, unrelated, and from the same population
as the cohorts you will assess. The bundle supports cohorts of up to as
many people as the panel has samples (larger cohorts are projected down).

A bundle sets the difficult regions aside as a run does (--difficult adds
BEDs, --no-difficult keeps none), and a run accepts it only with the same
regions. A bundle is tied to its territory. A genome bundle is built over whole
contigs; an exome bundle over the capture targets, and a run can use it
only with the same --assay exome, the same targets BED and the same
--padding (vcq refuses a mismatch before scanning). For a gnomAD bundle,
weighted by ancestry at run time, use 'vcq bundle gnomad'."""

BUNDLE_EPILOG = """\
examples:
  # genome bundle from a GRCh38 panel, then use it
  vcq bundle build --panel panel.vcf.gz --threads 8 --out panel.bundle.json
  vcq run cohort.bcf --bundle panel.bundle.json --out report/

  # exome bundle: same BED and padding as the runs that will use it
  vcq bundle build --panel panel.vcf.gz --assay exome \\
      --targets capture.bed --padding 50 --out panel.exome.bundle.json
  vcq run cohort.bcf --assay exome --targets capture.bed \\
      --bundle panel.exome.bundle.json --out report/

  # the simulated example
  vcq simulate --out example/
  vcq bundle build --panel example/panel.vcf.gz --build sim --out example/bundle.json"""


GNOMAD_DESCRIPTION = """\
Build an expectations bundle from gnomAD sites VCFs (per-group AC, AN and
nhomalt). The bundle keeps each group separately, so 'vcq run' weights it
by the cohort's inferred ancestry; it also records every PASS variant read,
so a run can mark each cohort variant as in gnomAD or novel.

Reads only biallelic PASS records inside the territory: the padded
targets for --assay exome, whole contigs for a genome. It sets the same
difficult regions aside as a run does (--difficult adds BEDs, --no-difficult
keeps none); a run accepts the bundle only with the same regions. Files may be whole
releases, per-chromosome files, or local subsets made with bcftools; each
file's contigs are found from its index. Analysed contigs (1-22, X) that
no file covers are left out of the bundle, and it should then be used
with --chroms limited to the contigs it covers.

The same --assay, --targets and --padding must be given to the runs that
use the bundle. The bundle is a folder (bundle.json, core.npz, sites/);
keep its files together. --threads reads parts of the sites in parallel.
Pre-processing steps and a complete example are in the README ('Build a
gnomAD exome bundle'); scripts/gnomad_bundle/ builds whole releases."""

GNOMAD_EPILOG = """\
examples:
  # exome bundle from a local subset of gnomAD v4.1 exomes (see README)
  vcq bundle gnomad --sites gnomad.exomes.targets.chr*.vcf.bgz \\
      --assay exome --targets capture.bed --padding 50 --threads 8 --out gnomad.exome.bundle/
  vcq run cohort.norm.bcf --assay exome --targets capture.bed \\
      --bundle gnomad.exome.bundle/ --out report/

  # genome bundle from slimmed gnomAD v4.1 genomes (scripts/gnomad_bundle/extract.sh)
  vcq bundle gnomad --sites gnomad.genomes.v4.1.slim.chr*.vcf.bgz --threads 16 \\
      --out gnomad.genomes.GRCh38.bundle/

  # from the v4.1 joint (exomes + genomes) file
  vcq bundle gnomad --sites gnomad.joint.v4.1.sites.chr22.vcf.bgz \\
      --field-format '{stat}_joint_{group}' --assay exome --targets capture.bed \\
      --out joint.chr22.bundle/"""


def _add_difficult(p: argparse.ArgumentParser) -> None:
    p.add_argument("--difficult", action="append", metavar="BED",
                   help="extra difficult-region BED (chrom start end [category [name [label]]]), added to "
                        "the regions vcq ships for GRCh37/GRCh38; repeatable")
    p.add_argument("--no-difficult", dest="split", action="store_false",
                   help="do not set difficult regions aside: every estimate covers the whole territory")


def _split(args: argparse.Namespace) -> bool:
    if args.difficult and not args.split:
        raise UsageError("--difficult and --no-difficult cannot be used together")
    return args.split


def _add_assay(p: argparse.ArgumentParser, modes: bool = True) -> None:
    exome = "exome needs --targets and --mode full" if modes else "exome needs --targets"
    p.add_argument("--assay", choices=["genome", "exome"], default="genome",
                   help=f"genome (default) or exome; {exome}")
    p.add_argument("--targets", help="capture-target BED (required with --assay exome)")
    p.add_argument("--padding", type=int, default=50,
                   help="bp added to each target before merging (default 50)")


RUN_DESCRIPTION = """\
Assess one multi-sample VCF/BCF without a truth set. vcq estimates false-
positive non-reference genotype calls per sample per Mb and sensitivity
with several independent estimators, reports each with its interval and how
well they agree, and writes an interactive HTML report.

Only autosomes 1-22 and X are analysed (named with or without 'chr').
On GRCh37/GRCh38 every run first checks relatedness and projects ancestry
from ~24,000 reference sites (turn off with --no-peddy). Optional inputs
switch on more estimators: --ped (transmission), --controls (direct
recall), --bundle (spectrum and rarefaction). Estimators whose inputs are
missing are reported as skipped, not as errors.

Exomes: pass --assay exome --targets capture.bed. Sites outside the padded
targets are dropped and counted, and every rate is per target Mb.

Difficult regions (segmental duplications, false duplications, centromeres,
telomeres, the X PAR and named loci such as 17q21.31) are set aside from every
estimate, the chromosome table and the windows, and reported as their own
slice; the summary says how many Mb that is. GRCh37/GRCh38 ship them; add more
with --difficult BED, or turn the split off with --no-difficult. A bundle must
have been built with the same regions ('vcq regions' lists them).

Outputs in --out: vcq.html (the report), report.json (everything in it),
estimates.tsv, samples.tsv, regions.bed (windows flagged as outliers),
controls.tsv when --controls is given, and novel_sites.tsv (variants absent
from gnomAD, in the main slice and in difficult regions, marked by its slice
column) with a gnomAD bundle that records variants. Each absent variant has
its genotype counts, het allele balance, inbreeding F, whether gnomAD has a
record within 10 and 200 bp, its distance to a target edge (exome) and a
class: artifact-shaped, other representation, gnomAD blind spot or
unexplained."""

RUN_EPILOG = """\
examples:
  # whole genome, 8 workers
  vcq run cohort.bcf --threads 8 --out report/

  # exome with a pedigree and an exome bundle built over the same targets
  vcq run cohort.bcf --assay exome --targets capture.bed --ped cohort.ped \\
      --bundle panel.exome.bundle.json --threads 8 --out report/

  # fast look at a large genome: 300 sampled 1-Mb windows
  vcq run cohort.bcf --mode quick --threads 8 --out quick/

  # one chromosome only
  vcq run cohort.bcf --chroms chr22 --out chr22/

  # the simulated example, checked against its known error rates
  vcq simulate --out example/
  vcq run example/balanced.vcf.gz --build sim --ped example/cohort.ped \\
      --controls example/controls.tsv --truth example/balanced.truth.json --out example/run/"""


def _add_common(p: argparse.ArgumentParser) -> None:
    p.add_argument("--build", default="GRCh38",
                   help="genome build: GRCh38 (default), GRCh37, b37 (GRCh37 without 'chr'), or sim; "
                        "relatedness and ancestry need GRCh37 or GRCh38")
    p.add_argument("--ped", help="pedigree (PED file); enables the transmission estimators. "
                                 "Optional: relatedness is checked either way")
    p.add_argument("--no-peddy", dest="peddy", action="store_false",
                   help="skip the relatedness check, pedigree validation and ancestry projection")
    p.add_argument("--quiet", action="store_true",
                   help="do not show the run's steps and the scan's progress on stderr")
    p.add_argument("--groups", metavar="TSV",
                   help="sample groups: tab-separated with a 'sample' column and one column per way of "
                        "grouping (for example center, generation, sex); results are reported for the "
                        "cohort and for every group")
    p.add_argument("--controls",
                   help="positive controls: tab-separated with header columns sample, chrom, pos, "
                        "ref, alt (variants known to be real in that sample); enables direct recall")
    p.add_argument("--reference", metavar="FASTA",
                   help="reference genome FASTA (uncompressed, with a .fai index); with --controls, "
                        "matches a control written differently in the VCF (shifted in a repeat, "
                        "split or merged) by comparing haplotypes, and sets aside controls whose REF "
                        "disagrees with it")
    p.add_argument("--bundle", help="expectations bundle (JSON) from 'vcq bundle build', or a gnomAD "
                                    "bundle (its folder); enables spectrum and rarefaction, and with a gnomAD bundle "
                                    "that records variants, per-sample novelty. Must match --assay, "
                                    "--targets and --padding")
    p.add_argument("--threads", type=int, default=1,
                   help="worker processes for the scan, one contig at a time (default 1; "
                        "needs an indexed VCF)")
    p.add_argument("--window", type=int, default=1_000_000,
                   help="window size in bp for the density track and the jackknife (default 1,000,000); "
                        "use a multiple of 100,000 to compare windows with a gnomAD bundle")
    p.add_argument("--mode", choices=["sketch", "quick", "full"], default="full",
                   help="full (default) scans everything; quick scans a seeded sample of windows "
                        "(300) and runs the estimators; sketch scans 30 windows and skips the "
                        "estimators (a sample and contig sanity check). quick and sketch are "
                        "genome-only")
    p.add_argument("--windows", type=int, help="number of windows for --mode quick or sketch "
                                               "(default 300 or 30)")
    p.add_argument("--seed", type=int, default=0,
                   help="random seed for window sampling (default 0)")
    p.add_argument("--max-related-samples", type=int, default=1000,
                   help="cap on samples used for relatedness (accepted but not used yet)")
    p.add_argument("--chroms", help="comma-separated contigs to restrict the run to (for example 22 or "
                                    "chr1,chr2); rates are then per Mb of these contigs")
    p.add_argument("--input-type", choices=["auto", "joint", "merged"], default="auto",
                   help="joint-genotyped, or merged from single-sample calls (e.g. bcftools merge); "
                        "default auto-detects. Merged input gets bounded estimates")
    _add_assay(p)
    p.add_argument("--out", required=True, help="output directory (created if needed)")


def _chroms(value: str | None) -> list[str] | None:
    """Split a ``--chroms`` value; ``None`` means every contig."""
    return value.split(",") if value else None


def _weights(value: str) -> dict[str, float]:
    """Parse ``--weights nfe=0.8,afr=0.2``."""
    out = {}
    for item in value.split(","):
        group, sep, weight = item.partition("=")
        try:
            out[group.strip()] = float(weight)
        except ValueError:
            sep = ""
        if not sep or not group.strip():
            raise UsageError(f"--weights: expected GROUP=WEIGHT, got {item!r}")
    return out


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="vcq", description=__doc__.splitlines()[0])
    parser.add_argument("--version", action="version", version=f"vcq {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

    p = sub.add_parser("run", help="assess one VCF", description=RUN_DESCRIPTION, epilog=RUN_EPILOG,
                       formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("vcf", help="multi-sample VCF or BCF (indexed, so --threads can scan contigs in parallel)")
    p.add_argument("--label", help="name for this callset in the report (default: the file name)")
    _add_difficult(p)
    p.add_argument("--truth", help="truth JSON from 'vcq simulate', shown beside the estimates "
                                   "(validation only)")
    _add_common(p)

    bundle = sub.add_parser("bundle", help="build an expectations bundle (from a panel, or from gnomAD)",
                            description="Build an expectations bundle. 'build' reads a panel of "
                                        "genotyped samples; 'gnomad' reads gnomAD sites VCFs. "
                                        "See 'vcq bundle build -h' and 'vcq bundle gnomad -h'.")
    actions = bundle.add_subparsers(dest="action", required=True, metavar="{build,gnomad}")

    p = actions.add_parser("build", help="bundle from a reference panel of genotyped, unrelated samples",
                           description=BUNDLE_DESCRIPTION, epilog=BUNDLE_EPILOG,
                           formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--panel", required=True,
                   help="reference panel VCF/BCF of unrelated samples "
                        "(indexed, so --threads can scan contigs in parallel)")
    p.add_argument("--build", default="GRCh38",
                   help="genome build of the panel: GRCh38 (default), GRCh37, b37, or sim; "
                        "must match the runs that use the bundle")
    p.add_argument("--threads", type=int, default=1, help="worker processes for the scan (default 1)")
    _add_assay(p, modes=False)
    _add_difficult(p)
    p.add_argument("--chroms", help="comma-separated contigs of the panel to build from (default: all); "
                                    "runs with or without --chroms accept the bundle")
    p.add_argument("--out", required=True, help="output bundle file (JSON)")

    p = actions.add_parser("gnomad", help="bundle from gnomAD sites VCFs, weighted by ancestry at run time",
                           description=GNOMAD_DESCRIPTION, epilog=GNOMAD_EPILOG,
                           formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--sites", nargs="+", required=True, metavar="VCF",
                   help="gnomAD sites VCFs, bgzipped and indexed (one per chromosome is fine); "
                        "local paths or https:// / gs:// URLs")
    p.add_argument("--build", default="GRCh38", help="genome build: GRCh38 (default) or GRCh37")
    _add_assay(p, modes=False)
    _add_difficult(p)
    p.add_argument("--groups", default="afr,eas,nfe,sas",
                   help="comma-separated gnomAD groups to keep (default afr,eas,nfe,sas, the ones "
                        "vcq's ancestry labels map to)")
    p.add_argument("--weights", metavar="GROUP=W,...",
                   help="fallback ancestry mix for runs that cannot infer ancestry (one chromosome, "
                        "--no-peddy), e.g. nfe=0.85,afr=0.05,eas=0.05,sas=0.05; replaces --groups. "
                        "Default: equal weights. Runs that infer ancestry re-weight the bundle anyway")
    p.add_argument("--field-format", default="{stat}_{group}",
                   help="INFO key spelling: '{stat}_{group}' (default; exomes and genomes files) or "
                        "'{stat}_joint_{group}' (v4 joint file)")
    p.add_argument("--min-people", type=int, default=100,
                   help="skip sites where any group has fewer genotyped people (default 100)")
    p.add_argument("--threads", type=int, default=1,
                   help="worker processes; each reads about 20 Mb of the sites at a time (default 1)")
    p.add_argument("--out", required=True,
                   help="output bundle folder (created): bundle.json, core.npz and sites/, kept together")

    p = sub.add_parser("regions", help="list the difficult regions vcq sets aside",
                       description="List the difficult regions (shipped for the build, plus --difficult BEDs) "
                                   "with their size in Mb. With --targets, also each region's Mb inside the "
                                   "padded capture targets and its share of them: what an exome run sets aside. "
                                   "Needs no VCF.")
    p.add_argument("--build", default="GRCh38", help="genome build: GRCh38 (default) or GRCh37")
    p.add_argument("--difficult", action="append", metavar="BED", help="extra difficult-region BED; repeatable")
    p.add_argument("--targets", help="capture-target BED")
    p.add_argument("--padding", type=int, default=50, help="bp added to each target before merging (default 50)")

    p = sub.add_parser("simulate", help="write a simulated example dataset with known error rates")
    p.add_argument("--out", required=True, help="output directory")
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--unrelated", type=int, default=80)
    p.add_argument("--families", type=int, default=20)
    p.add_argument("--panel", type=int, default=300)
    p.add_argument("--chrom-length", type=int, default=None,
                   help="bp per chromosome (default 3,000,000; 20,000,000 with --assay exome)")
    p.add_argument("--assay", choices=["genome", "exome"], default="genome",
                   help="exome also writes targets.bed, with truth per target Mb")
    p.add_argument("--target-fraction", type=float, default=0.02,
                   help="exome: fraction of each chromosome in targets (default 0.02)")
    p.add_argument("--padding", type=int, default=50,
                   help="exome: bp added to each target before merging (default 50)")
    p.add_argument("--merged", choices=["missing", "ref"],
                   help="also write each callset as if merged from single-sample calls: "
                        "non-carriers as ./. (missing) or as 0/0 without depth (ref)")
    return parser


def main(argv: list[str] | None = None) -> int:
    argv = sys.argv[1:] if argv is None else argv
    args = build_parser().parse_args(argv)
    args.typed = shlex.join(["vcq", *argv])
    try:
        return _dispatch(args)
    except UsageError as err:
        sys.exit(f"vcq {args.command}: {err}")
    except ValueError as err:
        # A bad --chroms is a usage error: report it without a traceback.
        if getattr(args, "chroms", None):
            sys.exit(f"vcq {args.command}: {err}")
        raise


def _dispatch(args: argparse.Namespace) -> int:

    if args.command == "run":
        from vcq.api import run
        from vcq.progress import SILENT, Progress

        progress = SILENT if args.quiet else Progress(tail=("write report",))
        result = run(args.vcf, build=args.build, pedigree=args.ped, controls=args.controls,
                     bundle=args.bundle, threads=args.threads, label=args.label, truth=args.truth,
                     window=args.window, mode=args.mode, windows=args.windows, seed=args.seed,
                     max_related_samples=args.max_related_samples, chroms=_chroms(args.chroms),
                     peddy=args.peddy, input_type=args.input_type,
                     assay=args.assay, targets=args.targets, padding=args.padding,
                     reference=args.reference, difficult=args.difficult, split=_split(args),
                     groups=args.groups, progress=progress)
        result.provenance["command"] = args.typed
        with progress.step("write report"):
            result.write(args.out)
        print(result.summary())
        print(f"\nreport: {os.path.join(args.out, 'vcq.html')}")

    elif args.command == "bundle" and args.action == "build":
        from vcq.api import panel_bundle

        provider = panel_bundle(args.panel, build=args.build, assay=args.assay, targets=args.targets,
                                padding=args.padding, threads=args.threads, difficult=args.difficult,
                                split=_split(args), chroms=_chroms(args.chroms))
        provider.save(args.out)
        print(f"bundle written: {args.out}  (panel of {provider.max_n})")

    elif args.command == "bundle" and args.action == "gnomad":
        from vcq.api import gnomad_bundle

        groups = tuple(g for g in args.groups.split(",") if g)
        weights = _weights(args.weights) if args.weights else None
        provider = gnomad_bundle(args.sites, build=args.build, assay=args.assay, targets=args.targets,
                                 padding=args.padding, groups=groups, field_format=args.field_format,
                                 min_people=args.min_people, weights=weights,
                                 difficult=args.difficult, split=_split(args), threads=args.threads)
        provider.save(args.out)
        meta = provider.meta
        print(f"bundle written: {args.out}")
        print(f"  {meta.get('n_sites', 0):,} PASS sites in the spectrum, {meta.get('n_skipped', 0):,} skipped "
              f"(a group under --min-people)")
        print(f"  {provider.n_known():,} variants recorded as known, "
              f"{meta.get('n_filtered', 0):,} of them non-PASS")
        if meta.get("n_hemizygous_x"):
            print(f"  {meta['n_hemizygous_x']:,} PASS sites on X outside the PAR known only "
                  "(not in the spectrum, as in the scan)")
        what = "main (outside difficult regions) autosomal territory" if meta.get("difficult") \
            else "autosomal territory"
        print(f"  {meta['territory_autosome_mb']:.2f} Mb of {what} on {', '.join(meta['contigs'])}")
        if meta["missing_contigs"]:
            print(f"  no sites for {', '.join(meta['missing_contigs'])}: use this bundle with "
                  f"--chroms {','.join(meta['contigs'])}")
        if not meta.get("has_total"):
            print("  no all-of-gnomAD totals: novelty is not available")

    elif args.command == "regions":
        from vcq.api import list_difficult_regions

        rows = list_difficult_regions(args.build, args.difficult, args.targets, args.padding)
        header = ["key", "category", "label", "mb"] + (["target_mb", "target_share"] if args.targets else [])
        print("\t".join(header))
        for r in rows:
            cells = [r["key"], r["category"], r["label"], f"{r['mb']:.3f}"]
            if args.targets:
                cells += [f"{r['target_mb']:.3f}", f"{100 * r['target_share']:.1f}%"]
            print("\t".join(cells))

    elif args.command == "simulate":
        from vcq.simulate import EXOME_CHROM_LENGTH, simulate

        length = args.chrom_length or (EXOME_CHROM_LENGTH if args.assay == "exome" else 3_000_000)
        manifest = simulate(args.out, n_unrelated=args.unrelated, n_families=args.families,
                            n_panel=args.panel, chrom_length=length, seed=args.seed,
                            merged=args.merged, assay=args.assay,
                            target_fraction=args.target_fraction, padding=args.padding)
        for label, info in manifest["modes"].items():
            print(f"{label:11s} true FP/Mb {info['fp_per_mb']:6.2f}  true sensitivity "
                  f"{info['sensitivity']:.3f}")
        print(f"\nwritten to {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
