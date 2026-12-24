"""The public entry point: :func:`run`.

The command line is a thin wrapper over this function, so anything it
does can be done from Python.

The flow of a run, top to bottom:

1. read sample names and the pedigree (:mod:`vcq.scan.sketch`),
2. scan the VCF once into counters (:mod:`vcq.scan`),
3. hand the counters to every estimator (:mod:`vcq.estimators`),
4. measure how well the estimators agree (:mod:`vcq.agreement`),
5. assemble a :class:`~vcq.results.RunResult`.
"""

from __future__ import annotations

import json
import os
import time
import warnings
from contextlib import closing
from dataclasses import replace
from itertools import islice

import numpy as np

from vcq import __version__, headline, provenance
from vcq.agreement import assess
from vcq.config import BUILDS, GenomeConfig, RunConfig, UsageError, core_name
from vcq.difficult_table import difficult_table
from vcq.estimators.base import MISSING_AS_UNKNOWN, Context, Estimate, Quantity, Skipped, all_estimators
from vcq.expectations.base import ExpectationProvider, check_bundle, check_difficult, load_provider
from vcq.groups import group_table, read_groups
from vcq.novel import classify, summarize
from vcq.progress import SILENT, Progress
from vcq.results import RunResult
from vcq.scan import ancestry as anc
from vcq.scan import input_type as input_kind
from vcq.scan import reader, scan
from vcq.scan.counters import Accumulator, ControlSet, Counters, NovelSite, window
from vcq.scan.difficult import DifficultRegions
from vcq.scan.fasta import Fasta
from vcq.scan.pedfile import ped_issues
from vcq.scan.plan import Region, plan_windows
from vcq.scan.sketch import (
    MALE,
    MIN_RELATEDNESS_DEPTH,
    Pedigree,
    PedigreeCheck,
    apply_check,
    families,
    infer_sex,
    relatedness_check,
    relative_pairs,
    reset_contradicted_sex,
    sex_check,
    sharing_background,
    spectrum_set,
)
from vcq.scan.territory import Territory


def _fit(estimates: list[Estimate]) -> dict:
    """Estimator agreement, plus the same over the autosomal estimates only.

    Agreement describes the reading the reported value comes from; with
    merged input both transmission readings would otherwise count twice.
    ``fit["autosomal"]`` leaves out hemizygous, which measures recurrent
    errors per Mb of X in males; the headline's agreement sentence and
    ``outlier`` tags read it. It also leaves out rarefaction's false calls
    when only part of the genome was scanned (decision 0040).
    """
    kept = [e for e in estimates if e.missing_as != MISSING_AS_UNKNOWN]
    fit = assess(kept)
    fit["autosomal"] = assess([
        e for e in kept
        if e.estimator != "hemizygous"
        and not (e.estimator == "rarefaction" and e.quantity == Quantity.FP_PER_MB and e.details.get("partial_genome"))
    ])
    return fit


def run(
    vcf: str,
    build: str = "GRCh38",
    pedigree: str | None = None,
    controls: str | None = None,
    bundle: str | None = None,
    threads: int = 1,
    label: str | None = None,
    truth: str | None = None,
    window: int = 1_000_000,
    mode: str = "full",
    windows: int | None = None,
    seed: int = 0,
    max_related_samples: int = 1000,
    chroms: list[str] | None = None,
    peddy: bool = True,
    input_type: str = "auto",
    assay: str = "genome",
    targets: str | None = None,
    padding: int = 50,
    reference: str | None = None,
    difficult: list[str] | None = None,
    split: bool = True,
    groups: str | None = None,
    progress: Progress = SILENT,
) -> RunResult:
    """Assess one multi-sample VCF.

    Parameters
    ----------
    vcf
        Path to a VCF or BCF. An index enables parallel scanning.
    build
        Genome build name; one of :data:`vcq.config.BUILDS`.
    pedigree
        Optional PED file. Enables the transmission estimator. On human
        builds, with the 1000 Genomes reference panel installed, the pedigree
        is checked against the genotypes and contradicted trios are excluded
        (``RunResult.pedigree_check``).
    controls
        Optional TSV of positive-control variants. Enables direct recall.
    bundle
        Optional expectations bundle: an empirical panel (``vcq bundle
        build``) or a gnomAD projection (:mod:`vcq.expectations.gnomad`).
        Enables the rarefaction estimator and expected-density comparisons.
    threads
        Worker processes for the scan.
    label
        Name for this callset; defaults to the file name.
    truth
        Optional truth JSON from ``vcq simulate``, shown in the report so
        estimates can be checked against known rates.
    window
        Window size in base pairs for the density track and the jackknife.
    mode
        ``"full"`` scans every window. ``"sketch"`` scans a small seeded
        sample and skips every estimator, for a fast sample/contig sanity
        check. ``"quick"`` scans a larger seeded sample and runs the
        estimators, trading precision for speed.
    windows
        Window budget for ``"sketch"`` or ``"quick"``; ``None`` uses the
        mode's default.
    seed
        Seed for window selection in sampled modes.
    max_related_samples
        Cap on samples considered for relatedness inference. Not yet used.
    chroms
        Restrict the run to these contigs, for example ``["22"]``. The scan,
        the window plan, every per-Mb denominator, and the tables then cover
        only these contigs. ``None`` uses every contig the VCF declares.
    peddy
        Check relatedness and ancestry (the default; the name predates
        vcq's own relatedness check, docs/decisions/0014). ``False`` skips
        both and records them as skipped, "disabled by user".
    input_type
        ``"auto"`` (detect), ``"joint"``, or ``"merged"`` (single-sample
        calls merged, for example with ``bcftools merge``). Merged input
        reports bounded estimates (one per reading of unknown genotypes).
        The decision and its evidence are in ``RunResult.input``.
    assay
        ``"genome"`` (the default) measures every rate over the contigs that
        produced sites. ``"exome"`` measures them over the capture targets
        in ``targets``: sites outside them are dropped and counted
        (``meta["n_off_target"]``), and every per-Mb denominator, the
        and the chromosome table use target bases.
    targets
        Capture-target BED; required with ``assay="exome"``, rejected with
        ``"genome"``. Matched to the VCF with or without ``chr``.
    padding
        Bases added to each end of every target before merging (default 50).
    reference
        Optional reference FASTA (uncompressed, with a ``.fai`` index). With
        ``controls``, a control missing at its own site is matched as a
        haplotype against its sample's calls nearby, and a control whose REF
        disagrees with the reference is set aside (docs/decisions/0024).
    difficult
        Extra difficult-region BEDs (``chrom start end [category [name
        [label]]]``), added to the regions vcq ships for GRCh37/GRCh38.
    split
        Set difficult regions aside (the default): every estimate, per-Mb
        rate, table and window then covers the territory minus them, and a
        positive control inside one is reported as ``difficult region``.
        ``False`` runs over the whole territory, as before the split.
    groups
        Optional groups TSV: a ``sample`` column and one column per way of
        grouping the samples (for example sequencing centre, generation,
        sex). Each group gets the per-sample metrics, allele balance, Ti/Tv,
        transmission and the variant spectrum beside the cohort's
        (``RunResult.groups``; :mod:`vcq.groups`, docs/groups.md).
    progress
        Where to show the run's steps and the scan's progress; silent by
        default. The CLI passes a :class:`vcq.progress.Progress` on stderr.

    Returns
    -------
    RunResult
        Estimates, per-sample metrics, and everything the report shows.

    Raises
    ------
    ValueError
        If ``chroms`` names a contig the VCF header does not declare, or one
        the build always excludes (Y, the mitochondrion).
    UsageError
        For an inconsistent ``assay``/``targets``/``padding``/``mode``
        (:func:`check_assay`), a malformed BED, targets that share no
        contig with the VCF, a bundle whose difficult regions differ from
        the run's, or ``difficult`` BEDs with a bundle that predates the
        split (with the shipped regions only, such a bundle turns the split
        off with a warning).
    """
    arguments = dict(locals())  # before any other name is bound
    check_assay(assay, targets, padding, mode)
    if reference and not controls:
        warnings.warn("vcq: --reference is used only with --controls; ignoring it", stacklevel=2)
    # Opened before the scan: a missing index should not cost a full scan.
    fasta = Fasta(reference) if reference and controls else None
    started = time.time()
    record = provenance.record(run, arguments)
    config = RunConfig(genome=BUILDS[build], threads=threads, window=window, check_pedigree=peddy)
    if chroms is not None:
        chroms = _check_chroms(chroms, reader.contig_names(vcf), config.genome)
    if assay == "exome":
        # The scan drops sites outside the targets and counts them.
        config = replace(config, targets=Territory.from_bed(targets, padding, config.genome))
        # Checked against declared names before the scan: a wrong BED should not
        # cost a full scan. Names, not lengths, since a header may omit lengths.
        declared = chroms if chroms is not None else reader.contig_names(vcf)
        if declared and not config.targets.covering(declared).intervals:
            raise UsageError(f"{targets}: targets share no contig with the VCF {vcf}")
    # Built once, before relatedness and the scan; a later check turns the
    # split off by setting ``regions`` to None with its reason.
    regions, difficult_status = _difficult_regions(config.genome, difficult or [], split)
    progress.plan(
        (["load bundle"] if bundle else [])
        + (["relatedness and ancestry"] if config.check_pedigree else [])
        + ["input check", "scan", "estimates"]
    )
    if bundle:
        progress.begin("load bundle")
    provider = load_provider(bundle) if bundle else None
    if bundle:
        progress.end()
    bundle_meta = provider.meta if provider is not None else None
    if provider is not None:
        # Before relatedness and the scan: a mismatched bundle should not cost a full scan.
        check_bundle(provider.meta, config.targets if assay == "exome" else Territory.from_regions([], config.genome))
        old = _old_gnomad_bundle(provider.meta)
        if old is not None:
            warnings.warn(f"vcq: {old}", stacklevel=2)
        bin_bp = provider.meta.get("window_bin")
        if mode == "full" and bin_bp and window % bin_bp:
            # Said before the scan. Against the median window a lost region vanishes (decision 0037).
            warnings.warn(
                f"vcq: --window {window} is not a multiple of the {bin_bp:,} bp bins of gnomAD's expectation, so "
                "windows are compared with the median window and a region with no calls is not flagged; "
                f"use a multiple of {bin_bp}",
                stacklevel=2,
            )
        # The bundle's sums must be over the same bases as the run's counts.
        if check_difficult(provider.meta, regions) == "off" and regions is not None:
            if difficult:
                # Regions the user asked for are not dropped silently; only
                # the shipped default gives way to an old bundle.
                raise UsageError(
                    f"the expectations bundle {bundle} predates the difficult-region split, so it cannot "
                    f"set aside the regions in {', '.join(difficult)}; rebuild the bundle with those "
                    "--difficult options, or run without them"
                )
            warnings.warn(
                f"vcq: the expectations bundle {bundle} predates the difficult-region split, so this run "
                "sets no difficult regions aside; rebuild the bundle to use the split",
                stacklevel=2,
            )
            regions, difficult_status = None, "off: bundle predates the split"
        lookup = provider.variant_lookup() if hasattr(provider, "variant_lookup") else None
        if lookup is not None:
            # The scan marks each variant as in the bundle's panel or novel.
            config = replace(config, known=lookup)
    if regions is not None:
        # The scan sees the regions on the run's contigs; the bundle fingerprint
        # stays the whole set's, so a whole-genome bundle still matches.
        scanned = regions.restricted(regions.union().covering(chroms)) if chroms is not None else regions
        config = replace(config, difficult=scanned)
    samples = reader.sample_names(vcf)
    # Read before the scan, so a malformed file fails fast.
    sample_groups = read_groups(groups, samples) if groups else None
    ped = Pedigree.from_ped(pedigree, samples) if pedigree else Pedigree.unrelated(samples)
    # Validate the pedigree before the scan, so trios the genotypes contradict
    # never reach the transmission counters.
    # Relatedness runs with or without a pedigree: without one, any related
    # pair is reported as unexpected (docs/decisions/0011).
    # Relatedness and ancestry share one read of the reference sites.
    if not config.check_pedigree:
        check = PedigreeCheck.skipped("disabled by user")
        ancestry = anc.AncestryResult.skipped("disabled by user")
    else:
        progress.begin("relatedness and ancestry")
        check, ancestry = _relatedness_and_ancestry(vcf, samples, pedigree, config.genome, chroms)
        progress.end()
    if pedigree:
        # Checked whether or not relatedness ran: the file's own consistency.
        check = replace(check, ped_issues=tuple(ped_issues(pedigree, samples)))
    n_trios_listed = int(len(ped.trios))
    ped, applied = apply_check(ped, check)
    # Close relatives leave the carrier spectrum before the scan fills it.
    ped, spectrum = _spectrum(ped, check, ancestry)
    ped, relatives = _relatives(ped, check, ancestry)
    control_set = ControlSet.from_tsv(controls, samples) if controls else None
    if fasta is not None:
        control_set = _control_sequences(control_set, fasta)
    # Ancestry labels split the carrier spectrum and weight a gnomAD bundle.
    ped, provider, stratum, mix = _strata(ped, ancestry, provider)
    spectrum = {**spectrum, **mix}
    progress.begin("input check")
    detection = _detect_input(vcf, ped, config, input_type)
    config = replace(config, input_type=detection.input_type)
    progress.end()

    sampled = mode in ("sketch", "quick")
    default_windows = {"sketch": 30, "quick": 300}
    if sampled:
        budget = windows if windows is not None else default_windows[mode]
        plan = plan_windows(reader.contig_names(vcf), reader.contig_lengths(vcf),
                            config.genome, mode, budget, config.window, seed, chroms)
        progress.begin("scan")
        result = scan(vcf, ped, config, control_set,
                      regions=[f"{c}:{s}-{e}" for c, s, e in plan], chroms=chroms, progress=progress)
        counters = result.counters
        territory = Territory.from_regions(plan, config.genome)
        windows_scanned, windows_total = len(plan), _total_windows(vcf, config, chroms)
    else:
        progress.begin("scan")
        result = scan(vcf, ped, config, control_set, chroms=chroms, progress=progress)
        counters = result.counters
        windows_scanned = windows_total = 0
    progress.end()
    progress.begin("estimates")
    if assay == "exome":
        # Rates cover the targets on contigs that produced a site, as genome
        # mode covers whole contigs that produced a site.
        territory = config.targets.covering(set(counters.chrom_nonref))
    elif not sampled:
        spans, unknown = _whole_contigs(set(counters.chrom_nonref), result.contigs, config.genome)
        territory = Territory.from_regions(spans, config.genome)
        if unknown:
            warnings.warn(
                f"vcq: no contig length for {unknown} (not in the VCF header or the "
                f"{config.genome.name} reference); these contigs are excluded from per-Mb rates",
                stacklevel=2,
            )
        if territory.autosome_mb <= 0:
            warnings.warn(
                "vcq: no usable autosomal length was found, so per-Mb rates are unavailable; "
                "check that the VCF's contigs match --build",
                stacklevel=2,
            )
    unseen = _contigs_unseen_by_bundle(bundle_meta, counters.chrom_nonref, config.genome)
    if unseen:
        warnings.warn(
            f"vcq: the expectations bundle {bundle} was built from {', '.join(bundle_meta['contigs'])} only, "
            f"so for {', '.join(unseen)} the panel's pooled density stands in",
            stacklevel=2,
        )
    split_sizes = {}
    whole_territory = territory
    if config.difficult is not None:
        # Every denominator below is the main slice's: the territory minus the regions.
        union = config.difficult.union()
        difficult_mb = territory.intersect(union).autosome_mb
        territory = territory.subtract(union)
        split_sizes = {
            "main_autosome_mb": territory.autosome_mb,
            "difficult_autosome_mb": difficult_mb,
            # X in full, PAR included, so the run summary covers the whole territory.
            "main_x_mb": _x_mb(territory),
            "difficult_x_mb": _x_mb(whole_territory.intersect(union)),
        }
    autosome_mb, x_mb = territory.autosome_mb, territory.x_mb
    if hasattr(provider, "with_scanned"):
        # Chromosomes differ in density, so a run of some of them gets its own expected total.
        provider = provider.with_scanned({
            core: float((iv[:, 1] - iv[:, 0] + 1).sum()) / 1e6
            for core, iv in territory.intervals.items() if not config.genome.is_x(core)
        })
        genome_mb = float(provider.meta["callable_mb"])
        if "by_contig" not in provider.sums and assay == "genome" and not sampled and autosome_mb < 0.95 * genome_mb:
            warnings.warn(
                f"vcq: this run covers {autosome_mb:,.0f} Mb of the bundle's {genome_mb:,.0f}, and the bundle has no "
                "density per chromosome, so spectrum and rarefaction compare it with a genome-wide number of "
                "sites; their recall and false calls may be wrong. Rebuild the bundle to fix this",
                stacklevel=2,
            )
    n_difficult_sites = result.difficult.n_sites if result.difficult is not None else 0
    off_target_fraction, kb_occupancy = _assay_checks(counters, territory, assay, n_difficult_sites)
    # Territory bp per contig with sites: the chromosome and per-sample tables' denominators.
    # Sampled genome modes keep whole-contig lengths on purpose (spec: genome numbers unchanged),
    # less any difficult bases.
    if sampled:
        lengths = _main_lengths(
            _contig_lengths(counters.chrom_nonref, result.contigs, config.genome), config.difficult, config.genome
        )
    else:
        lengths = territory.lengths(counters.chrom_nonref)

    full_evidence = input_kind.evidence(counters)
    full_call, _ = input_kind.detect(full_evidence, detection.hints)
    if detection.source == "auto" and full_call != detection.input_type and full_evidence.unknown_fraction is not None:
        warnings.warn(
            f"vcq: input detected as {detection.input_type} from the start of the file, but the whole "
            f"scan looks {full_call}; rerun with --input-type {full_call} if that is right",
            stacklevel=2,
        )
    detection = replace(detection, full_scan=full_evidence.to_dict())

    for message in check_build(result.contigs, config.genome):
        warnings.warn(f"vcq: {message}", stacklevel=2)
    if check.status == "ok" and pedigree:
        # The sex check needs the scan's X counts, so it runs after the scan.
        check = _with_sex_check(check, ped, counters)
        ped, applied["sex_reset"] = reset_contradicted_sex(ped, check)
    ped = replace(ped, sex=infer_sex(counters.x_het, counters.x_homalt, ped.sex))
    context = {"spectrum_stratum": stratum, "pairs": tuple(check.pairs), "n_pruned": len(spectrum["pruned"]),
               "relatives": relatives}
    labels = tuple(ancestry.label) if ancestry.status == "ok" else None
    ctx = Context(counters, ped, config, autosome_mb, x_mb, provider, control_set,
                  input_type=detection.input_type, ancestry=labels, **context, territory=territory,
                  difficult=config.difficult,
                  chroms=tuple(chroms) if chroms is not None else None)

    estimates: list[Estimate] = []
    skipped: list[Skipped] = []
    if mode == "sketch":
        skipped = [Skipped(e.name, "sketch mode runs no estimators") for e in all_estimators()]
    else:
        for estimator in all_estimators():
            outcome = estimator.estimate(ctx)
            if isinstance(outcome, Skipped):
                skipped.append(outcome)
            else:
                estimates.extend(outcome)

    calls_per_mb = float((counters.het + counters.homalt).mean() / autosome_mb) if autosome_mb > 0 else 0.0
    extra = {}
    novel = {"status": "off", "reason": "no gnomAD bundle with variant positions"}
    if config.known is not None:
        # Every novel variant is listed, those in difficult regions after the
        # main slice's, so setting regions aside hides none of them.
        difficult_novel = result.difficult.novel_sites if result.difficult is not None else []
        extra["novel_sites"], novel = _novel_classes(
            [(s, "main") for s in counters.novel_sites] + [(s, "difficult") for s in difficult_novel],
            provider, Territory.from_bed(targets, 0, config.genome) if assay == "exome" else None,
            len(samples),
        )
    windows, window_reference = _window_table(
        counters, config, provider, territory, n_samples=len(samples),
        sampled=windows_scanned < windows_total,
    )
    if config.difficult is not None:
        difficult_summary = difficult_table(
            counters,
            result.tallies,
            config.difficult,
            whole_territory,
            samples,
            provider,
            ancestry,
            full=regions,
            sampled=windows_scanned < windows_total,
        )
    else:
        difficult_summary = {"status": difficult_status}
    sample_rows = _with_expectations(
        _sample_table(counters, ped, autosome_mb, ancestry, novelty=config.known is not None),
        counters, lengths, config.genome, provider, ancestry,
    )
    run_result = RunResult(
        label=label or os.path.basename(vcf).split(".")[0],
        estimates=estimates,
        skipped=skipped,
        samples=sample_rows,
        chromosomes=_chromosome_table(counters, ped, lengths, config.genome, provider, ancestry,
                                      gnomad_status=config.known is not None and config.known.has_filtered),
        windows=windows,
        meta={
            "vcf": vcf, "build": build, "pedigree": pedigree, "controls": controls,
            "reference": reference if fasta is not None else None,
            "bundle": bundle, "groups": groups, "n_samples": len(samples), "n_founders": ped.n_founders,
            "n_trios": int(len(ped.trios)), "n_trios_listed": n_trios_listed,
            "n_spectrum": ped.n_spectrum,
            "n_sites": counters.n_sites,
            "n_skipped_multiallelic": counters.n_skipped, "class_sites": dict(counters.class_sites),
            "autosome_mb": autosome_mb,
            "x_mb": x_mb,
            "assay": assay, "territory": {**territory.to_dict(), **split_sizes}, "n_off_target": counters.n_off_target,
            "bundle_unseen_contigs": unseen,
            "off_target_fraction": off_target_fraction, "kb_occupancy": kb_occupancy,
            "mode": mode, "windows_scanned": windows_scanned, "windows_total": windows_total,
            "sampled_fraction": (windows_scanned / windows_total) if windows_total else 1.0,
            "seed": seed, "scanned_mb": autosome_mb, "chroms": chroms,
            "input_type": detection.input_type,
            "calls_per_mb": calls_per_mb, "has_ad": counters.has_ad,
            # Founder singletons per founder per Mb: the headline's share of private calls that are false.
            "singletons_per_mb": ctx.singletons_per_mb if ped.n_spectrum and autosome_mb > 0 else None,
            "singletons": ctx.singletons.to_dict(),
            "novelty": _novelty(counters, ped, autosome_mb, provider, ancestry, result.difficult)
            if config.known is not None
            else None,
            "window_reference": window_reference,
            "difficult": _difficult_meta(config.difficult, difficult_status, difficult_summary, whole_territory),
            "seconds": round(time.time() - started, 2), "threads": threads,
            "vcq_version": __version__,
        },
        truth=json.load(open(truth)) if truth else None,
        pedigree_check={**check.to_dict(), **applied},
        ancestry=ancestry.to_dict(),
        spectrum=spectrum,
        fit=_fit(estimates),
        input=detection.to_dict(),
        difficult=difficult_summary,
        novel=novel,
        groups=group_table(sample_groups, counters, ped, sample_rows, estimates, autosome_mb)
        if mode != "sketch" and autosome_mb > 0
        else {"status": "off", "reason": "sketch mode" if mode == "sketch" else "no autosomal territory"},
        provenance=record,
        _extra=extra,
    )
    run_result.headline = headline.build(run_result.to_dict())
    progress.end()
    return run_result


# --------------------------------------------------------------------------
# Joint or merged input.
# --------------------------------------------------------------------------

#: Records read from the start of the file to decide joint versus merged.
#: The decision must precede the scan, because merged input changes what
#: the scan counts; the whole scan's evidence is checked against it after.
PRESCAN_RECORDS = 20_000
# Assay sanity checks. About 2% of records in the 2,924-sample cohort lie outside
# V7 + 50 bp, so 10% off target means a wrong kit, a genome VCF or too little
# padding. An exome fills 0.068 of 1-kb bins (chr1 + chr17); a genome fills most.
OFF_TARGET_WARN = 0.10
EXOME_OCCUPANCY = 0.25
MIN_ASSAY_SITES = 5000  # fewer records say nothing either way
MIN_EMPTY_WINDOW_CALLS = 1.0  # expected calls per person for a window with no record to be listed (decision 0037)
MIN_WINDOW_TARGET_BP = 5000  # windows with fewer target (or main) bases are too noisy to rate (decision 0023)


def _control_sequences(controls: ControlSet, fasta: Fasta) -> ControlSet:
    """Read the reference around each control whose sample is in the VCF."""
    numbers = {number for hits in controls.index.values() for number, _ in hits}
    sequence = {}
    for number in sorted(numbers):
        row = controls.rows[number]
        lo, hi = window(row)
        lo = max(lo, 1)
        bases = fasta.fetch(row["chrom"], lo, hi)
        if bases:
            sequence[number] = (lo, bases)
    if numbers and not sequence:
        warnings.warn(f"vcq: no control's contig is in {fasta.path}; controls match by exact alleles only",
                      stacklevel=3)
    return replace(controls, sequence=sequence)


def _detect_input(vcf: str, ped: Pedigree, config: RunConfig, requested: str) -> input_kind.InputDetection:
    """Decide joint or merged from header hints and the first records."""
    hints = input_kind.header_hints(reader.header_lines(vcf))
    acc = Accumulator(ped, replace(config, input_type=input_kind.JOINT))
    with closing(reader.iter_sites(vcf)) as sites:
        for site in islice(sites, PRESCAN_RECORDS):
            acc.add(site)
    return input_kind.resolve(requested, input_kind.evidence(acc.counters), hints)


# --------------------------------------------------------------------------
# Difficult regions: set aside from the main estimates.
# --------------------------------------------------------------------------

def _difficult_regions(genome: GenomeConfig, beds: list[str], split: bool) -> tuple[DifficultRegions | None, str]:
    """The run's difficult regions (shipped plus ``beds``) and the split's status.

    Returns
    -------
    regions, status
        ``None`` with ``"off: <reason>"`` when the split is off (``split``
        is False, or the build ships none and no BED was given), else the
        regions with ``"on"``.
    """
    if not split:
        return None, "off: disabled by user"
    user = DifficultRegions.from_beds(beds, genome, with_par=False) if beds else None
    regions = DifficultRegions.combine(DifficultRegions.shipped(genome), user)
    if regions is None:
        return None, "off: no difficult regions for this build"
    return regions, "on"


def panel_bundle(
    panel: str,
    build: str = "GRCh38",
    assay: str = "genome",
    targets: str | None = None,
    padding: int = 50,
    threads: int = 1,
    difficult: list[str] | None = None,
    split: bool = True,
    chroms: list[str] | None = None,
):
    """Build an empirical expectations bundle from a reference panel VCF.

    ``difficult`` and ``split`` are as for :func:`run`: the bundle sets the
    same regions aside, so a default run on GRCh37/GRCh38 accepts it.
    ``chroms`` restricts the scan to those contigs; the bundle still records
    the whole regions' fingerprint, so runs with or without ``--chroms`` accept it.

    Raises
    ------
    UsageError
        Bad assay options or an unknown build.
    """
    from vcq.expectations.empirical import build_bundle

    check_assay(assay, targets, padding, "full")
    if build not in BUILDS:
        raise UsageError(f"unknown build {build!r}; use one of {', '.join(BUILDS)}")
    genome = BUILDS[build]
    territory = Territory.from_bed(targets, padding, genome) if assay == "exome" else None
    regions, _ = _difficult_regions(genome, difficult or [], split)
    if chroms is not None:
        chroms = _check_chroms(chroms, reader.contig_names(panel), genome)
    return build_bundle(panel, RunConfig(genome=genome, threads=threads, difficult=regions), territory, chroms)


def list_difficult_regions(
    build: str = "GRCh38",
    difficult: list[str] | None = None,
    targets: str | None = None,
    padding: int = 50,
) -> list[dict]:
    """Each difficult region's size, in the genome and (with ``targets``) in the padded targets.

    Parameters
    ----------
    build
        Genome build.
    difficult
        Extra difficult-region BEDs, added to the shipped regions.
    targets, padding
        Capture-target BED and padding, as for :func:`run`.

    Returns
    -------
    list of dict
        One per region: ``key``, ``category``, ``label``, ``mb`` (all contigs
        of the build's regions, in Mb) and, with targets, ``target_mb`` (Mb
        inside the padded targets) and ``target_share`` (fraction of the
        targets' Mb).

    Raises
    ------
    UsageError
        Unknown build, or no regions for it and no ``difficult`` BED.
    """
    if build not in BUILDS:
        raise UsageError(f"unknown build {build!r}; use one of {', '.join(BUILDS)}")
    genome = BUILDS[build]
    regions, status = _difficult_regions(genome, difficult or [], True)
    if regions is None:
        raise UsageError(f"no difficult regions: {status.removeprefix('off: ')}; give one with --difficult")
    padded = Territory.from_bed(targets, padding, genome) if targets else None
    rows = []
    for r in regions.regions:
        row = {"key": r.key, "category": r.category, "label": r.label, "mb": r.intervals.total_bp() / 1e6}
        if padded is not None:
            inside = r.intervals.intersect(padded).total_bp() / 1e6
            whole = padded.total_bp() / 1e6
            row["target_mb"] = inside
            row["target_share"] = inside / whole if whole > 0 else 0.0
        rows.append(row)
    return rows


def _contigs_unseen_by_bundle(meta: dict | None, scanned, genome: GenomeConfig) -> list[str]:
    """Analysed contigs a run scanned that an empirical bundle's panel never covered.

    Bundles that list no ``contigs`` (older ones) and gnomAD bundles (which
    have their own ``--chroms`` advice) give ``[]``.
    """
    if not meta or meta.get("bundle_kind") == "gnomad" or not meta.get("contigs"):
        return []
    seen = set(meta["contigs"])
    return sorted({core_name(c) for c in scanned if genome.analyzed(c)} - seen)


def _x_mb(territory: Territory) -> float:
    """Megabases on X in ``territory``, PAR included."""
    core = core_name(territory.genome.x_chrom)
    return sum(int((iv[:, 1] - iv[:, 0] + 1).sum()) for c, iv in territory.intervals.items() if c == core) / 1e6


def _difficult_meta(
    regions: DifficultRegions | None, status: str, table: dict | None = None, territory: Territory | None = None
) -> dict:
    """``meta["difficult"]``: the split's status, and with it on, the regions' summary.

    ``bundle_fingerprint`` is the unrestricted set's, which a bundle must
    match; ``fingerprint`` is the regions scanned (restricted by ``--chroms``).
    With the difficult ``table``, each region gains ``mb``, its megabases in
    the run's territory (autosomes and PAR, as the table's rows). With the
    run's whole ``territory``, each also gains ``territory_mb``, its
    megabases there on every analysed contig including non-PAR X, which the
    run summary lists.
    """
    if regions is None:
        return {"status": status}
    meta = {"status": status, **regions.to_meta(), "bundle_fingerprint": regions.bundle_fingerprint()}
    if table is not None:
        mb = {row["key"]: row["mb"] for row in table["rows"]}
        meta["regions"] = [{**r, "mb": mb[r["key"]]} for r in meta["regions"]]
    if territory is not None:
        inside = {r.key: r.intervals.intersect(territory).total_bp() / 1e6 for r in regions.regions}
        meta["regions"] = [{**r, "territory_mb": inside[r["key"]]} for r in meta["regions"]]
    return meta


# --------------------------------------------------------------------------
# Build consistency and per-Mb normalization.
# --------------------------------------------------------------------------

def check_build(header_lengths: dict[str, int], genome: GenomeConfig) -> list[str]:
    """Warn when the VCF header disagrees with the chosen build.

    A length mismatch for a contig the build knows is a strong sign of the
    wrong ``--build`` (an hg19 VCF scanned as GRCh38). When the header
    declares contigs but none match the build's naming, that is flagged too,
    because a GRCh37/b37 file run under GRCh38 would silently lose its sex
    chromosome and every contig-length fallback.

    Parameters
    ----------
    header_lengths
        Contig lengths from the VCF header.
    genome
        The chosen build. Builds with no reference lengths (the simulated
        build) are never flagged.

    Returns
    -------
    list of str
        Human-readable warnings, empty when the header looks consistent.
    """
    ref = genome.reference_lengths
    if not ref or not header_lengths:
        return []
    overlap = [c for c in header_lengths if genome.analyzed(c) and genome.reference_length(c)]
    if not overlap:
        return [
            f"none of the VCF's contigs match {genome.name} names "
            f"(for example {genome.x_chrom}); is --build correct?"
        ]
    mismatched = sorted(c for c in overlap if header_lengths[c] != genome.reference_length(c))
    if mismatched:
        c = mismatched[0]
        return [
            f"contig {c} length {header_lengths[c]} does not match {genome.name} "
            f"({genome.reference_length(c)}); is --build correct?"
        ]
    return []


def _whole_contigs(
    scanned: set[str], header_lengths: dict[str, int], genome: GenomeConfig
) -> tuple[list[Region], list[str]]:
    """Whole-contig spans over the contigs actually scanned: a genome run's territory.

    The denominator for per-Mb rates is the contigs that produced at least
    one site, not every contig the header declares; otherwise a single
    chromosome is divided by the whole genome. Each contig's length is taken
    from the VCF header when present, and from the build's reference lengths
    when the header omits it (a common FreeBayes habit).

    Parameters
    ----------
    scanned
        Names of contigs that produced sites (``counters.chrom_nonref`` keys).
        Excluded contigs never appear here, since the scan drops them.
    header_lengths
        Contig lengths from the VCF header; may be missing or zero.
    genome
        The genome build, for the reference-length fallback.

    Returns
    -------
    spans, unknown
        ``(contig, 1, length)`` for each scanned contig with a known length,
        sorted by name, and the sorted names of scanned contigs with no known
        length (they contribute nothing rather than dividing by zero).
    """
    spans: list[Region] = []
    unknown: list[str] = []
    for contig in sorted(scanned):
        length = header_lengths.get(contig) or genome.reference_length(contig)
        if length > 0:
            spans.append((contig, 1, length))
        else:
            unknown.append(contig)
    return spans, unknown


def _contig_lengths(names, header_lengths: dict[str, int], genome: GenomeConfig) -> dict[str, int]:
    """Whole-contig bp (header, else the build's reference length) for ``names`` with a known length."""
    out = {}
    for name in names:
        length = header_lengths.get(name) or genome.reference_length(name)
        if length > 0:
            out[name] = length
    return out


def _main_lengths(lengths: dict[str, int], difficult: DifficultRegions | None, genome: GenomeConfig) -> dict[str, int]:
    """``lengths`` (whole-contig bp) less each contig's difficult bases; unchanged without regions.

    Contigs left with no main bases are omitted, as :meth:`Territory.lengths` omits them.
    """
    if difficult is None:
        return lengths
    whole = Territory.from_regions([(name, 1, length) for name, length in lengths.items()], genome)
    return whole.subtract(difficult.union()).lengths(lengths)


def _total_windows(vcf: str, config: RunConfig, chroms: list[str] | None = None) -> int:
    """Windows the whole genome (or just ``chroms``) would tile, for the sampled fraction."""
    plan = plan_windows(reader.contig_names(vcf), reader.contig_lengths(vcf),
                        config.genome, "full", None, config.window, 0, chroms)
    return len(plan)


#: Assays :func:`run` accepts.
ASSAYS = ("genome", "exome")


def check_assay(assay: str, targets: str | None, padding: int, mode: str) -> None:
    """Reject inconsistent ``assay``, ``targets``, ``padding`` and ``mode`` before any file is read.

    Raises
    ------
    UsageError
        For an unknown assay, an exome without targets, a genome with
        targets, negative padding, or an exome in a sampled mode (sampled
        windows are planned over whole contigs, so exomes need ``--mode full``).
    """
    if assay not in ASSAYS:
        raise UsageError(f"unknown assay {assay!r}; use one of {', '.join(ASSAYS)}")
    if assay == "exome" and not targets:
        raise UsageError("--assay exome needs --targets BED (the capture targets)")
    if assay == "genome" and targets:
        raise UsageError("--targets is only used with --assay exome")
    if padding < 0:
        raise UsageError(f"--padding must be >= 0, got {padding}")
    if assay == "exome" and mode in ("sketch", "quick"):
        raise UsageError(f"--mode {mode} samples whole-genome windows; use --mode full with --assay exome")


GNOMAD_GROUPS = ("afr", "eas", "nfe", "sas")


#: Length in bp of the parts of the panel a bundle build reads in each worker.
BUNDLE_CHUNK = 20_000_000


def gnomad_bundle(
    sites: list[str],
    build: str = "GRCh38",
    assay: str = "genome",
    targets: str | None = None,
    padding: int = 50,
    groups: tuple[str, ...] = GNOMAD_GROUPS,
    field_format: str = "{stat}_{group}",
    min_people: int = 100,
    weights: dict[str, float] | None = None,
    difficult: list[str] | None = None,
    split: bool = True,
    threads: int = 1,
    chunk: int = BUNDLE_CHUNK,
):
    """Build a gnomAD expectations bundle from one or more sites VCFs.

    Each file's contigs are found from its index, so per-chromosome files
    can be passed together. The bundle's territory is the analysed contigs
    the files cover: whole contigs for a genome, the padded targets on
    those contigs for an exome. Its fingerprint is still the whole BED's,
    so a run with the same targets and ``--chroms`` limited to the covered
    contigs accepts it.

    Parameters
    ----------
    sites
        Indexed gnomAD sites VCFs (bgzipped, ``.tbi`` or ``.csi``), local
        paths or URLs htslib can read.
    build, assay, targets, padding
        As for :func:`run`; the bundle is used only by runs with the same.
    groups
        gnomAD groups to keep (INFO key suffixes). The default four are the
        ones vcq's ancestry labels map to.
    field_format
        INFO key spelling, see :func:`vcq.scan.reader.gnomad_sites`.
    min_people
        Sites where any group has fewer genotyped people are not used for
        the spectrum (they still count as known variants).
    weights
        Group to share of the cohort, used only by runs that cannot infer
        ancestry (a single chromosome, ``--no-peddy``, other builds); runs
        that infer it re-weight the bundle by their own samples. Replaces
        ``groups`` when given. Default: equal weights over ``groups``.
    difficult, split
        As for :func:`run`: the bundle sets the same difficult regions aside
        (shipped for GRCh37/GRCh38, plus ``difficult`` BEDs) and stores its
        main slice's sums, with per-region sums beside them. A run accepts
        the bundle only with the same regions (docs/decisions/0026).
    threads
        Worker processes. The sites are read in parts of about ``chunk`` bp,
        each in a worker, and merged in genomic order; the bundle is the
        same as with one process.
    chunk
        Length in bp of the parts read by each worker.

    Returns
    -------
    GnomadProvider
        ``meta["contigs"]`` lists the covered contigs and
        ``meta["missing_contigs"]`` the analysed ones no file covered.

    Raises
    ------
    UsageError
        Bad assay options, a contig found in two files, or no file holding
        a record on any analysed contig.
    """
    from vcq.expectations.gnomad import OCCUPANCY_MARGIN

    check_assay(assay, targets, padding, "full")
    if build not in BUILDS:
        raise UsageError(f"unknown build {build!r}; use one of {', '.join(BUILDS)}")
    genome = BUILDS[build]
    regions, _ = _difficult_regions(genome, difficult or [], split)
    if weights is not None:
        groups = tuple(weights)
    if not groups:
        raise UsageError("name at least one gnomAD group")
    full = Territory.from_bed(targets, padding, genome) if assay == "exome" else None
    def contig_order(core: str) -> tuple[int, str]:
        return (int(core), "") if core.isdigit() else (10**6, core)

    if full is not None:
        wanted = sorted(full.intervals, key=contig_order)
    elif genome.primary is not None:
        wanted = sorted(genome.primary, key=contig_order)
    else:
        raise UsageError(f"build {build} lists no primary contigs; a gnomAD genome bundle needs GRCh37 or GRCh38")

    owner: dict[str, tuple[str, str]] = {}  # core -> (path, contig as the file spells it)
    for path in sites:
        candidates = [n for n in reader.contig_names(path) if core_name(n) in wanted]
        for name in reader.contigs_with_records(path, candidates):
            core = core_name(name)
            if core in owner:
                raise UsageError(f"contig {name} has records in both {owner[core][0]} and {path}")
            owner[core] = (path, name)
    if not owner:
        raise UsageError("no sites file has records on the territory's contigs "
                         f"({', '.join(wanted[:5])}{'...' if len(wanted) > 5 else ''}); "
                         "check the files are indexed and match the build")
    names = [owner[c][1] for c in wanted if c in owner]
    if full is not None:
        territory = full.covering(names)
    else:
        lengths = genome.reference_lengths
        spans = []
        for name in names:
            core = core_name(name)
            length = lengths.get(name) or lengths.get(f"chr{core}") or lengths.get(core)
            if length is None:
                raise UsageError(f"no reference length for {name} in build {build}")
            spans.append((name, 1, length))
        territory = Territory.from_regions(spans, genome)

    parts = []
    for name in names:
        path = owner[core_name(name)][0]
        # Widened for occupancy only; the accumulator keeps the margin's sites out of everything else.
        widened = _widened(territory.spans([name]), OCCUPANCY_MARGIN)
        parts += [(path, piece) for piece in _chunks(widened, chunk)]
    shared = (list(groups), territory, min_people, regions, OCCUPANCY_MARGIN, field_format)
    jobs = [(shared, path, piece) for path, piece in parts]
    if threads > 1 and len(jobs) > 1:
        from multiprocessing import Pool

        with Pool(min(threads, len(jobs))) as pool:
            filled = pool.imap(_fill_bundle_part, jobs)
            total = next(filled)
            for part in filled:  # in genomic order, as merge asks
                total.merge(part)
    else:
        total = _fill_bundle_part(jobs[0])
        for job in jobs[1:]:
            total.merge(_fill_bundle_part(job))
    provider = total.finish(weights or {g: 1.0 for g in groups},
                            source="gnomAD sites: " + ", ".join(os.path.basename(p) for p in sites))
    provider.meta["contigs"] = names
    provider.meta["missing_contigs"] = [c for c in wanted if c not in owner]
    return provider


def _chunks(spans: list[Region], size: int) -> list[list[str]]:
    """``spans`` (one contig, sorted) grouped into region lists of about ``size`` bp each.

    A span longer than ``size`` is cut into pieces; a record is read from
    the piece its POS lies in, so none is read twice.
    """
    out: list[list[str]] = []
    current: list[str] = []
    filled = 0
    for chrom, start, end in spans:
        while start <= end:
            stop = min(end, start + size - filled - 1)
            current.append(f"{chrom}:{start}-{stop}")
            filled += stop - start + 1
            start = stop + 1
            if filled >= size:
                out.append(current)
                current, filled = [], 0
    if current:
        out.append(current)
    return out


def _fill_bundle_part(job: tuple):
    """One part of a gnomAD bundle build: the sites of ``regions`` in ``path``."""
    from vcq.expectations.gnomad import BundleAccumulator

    (groups, territory, min_people, regions, margin, field_format), path, pieces = job
    acc = BundleAccumulator(groups, territory, min_people, regions, margin)
    for site in reader.gnomad_sites(path, groups, regions=pieces, field_format=field_format, filtered=True):
        acc.add(site)
    return acc


def _widened(spans: list[Region], margin: int) -> list[Region]:
    """``spans`` (sorted within each contig) each widened by ``margin`` bp, start clipped at 1.

    Spans that come to overlap or touch are merged, so no record is read twice.
    """
    out: list[Region] = []
    for chrom, start, end in spans:
        start, end = max(1, start - margin), end + margin
        if out and out[-1][0] == chrom and start <= out[-1][2] + 1:
            out[-1] = (chrom, out[-1][1], max(out[-1][2], end))
        else:
            out.append((chrom, start, end))
    return out


def _old_gnomad_bundle(meta: dict) -> str | None:
    """The warning for a gnomAD bundle built before version 9, else ``None``."""
    from vcq.expectations.gnomad import BUNDLE_KIND

    version = int(meta.get("bundle_version") or 0)
    if meta.get("bundle_kind") != BUNDLE_KIND or version >= 9:
        return None
    return (
        f"gnomAD bundle version {version} has no transition densities or occupancy bins: titv is "
        "uncalibrated and absent sites are not compared with gnomAD's neighbourhood; rebuild with "
        "'vcq bundle gnomad' for both"
    )


def _check_chroms(chroms: list[str], declared: list[str], genome: GenomeConfig) -> list[str]:
    """Validate a ``--chroms`` list against the VCF header and the build.

    Returns the names stripped and de-duplicated, in the order given. A typo
    or the wrong naming convention (``chr22`` against a b37 file) is an error
    rather than an empty run, which would otherwise report nothing quietly.
    """
    names = list(dict.fromkeys(c.strip() for c in chroms if c.strip()))
    if not names:
        raise ValueError("chroms is empty")
    missing = [c for c in names if c not in declared]
    if missing:
        shown = ", ".join(declared[:5]) + (", ..." if len(declared) > 5 else "")
        raise ValueError(f"contig(s) {missing} are not declared in the VCF header (it has {shown})")
    excluded = [c for c in names if not genome.analyzed(c)]
    if excluded:
        kept = "autosomes 1-22 and X" if genome.primary is not None else "contigs outside " + ", ".join(genome.excluded)
        raise ValueError(f"contig(s) {excluded} are never analysed for build {genome.name} (only {kept})")
    return names


# --------------------------------------------------------------------------
# Tables for the report. Each is a small pure function of the counters.
# --------------------------------------------------------------------------

#: Fewest samples for which a robust-z outlier flag is trustworthy. Below
#: this, the median and MAD are too unstable and a single sample dominates.
_MIN_OUTLIER_SAMPLES = 10


def _robust_z(values: np.ndarray) -> np.ndarray:
    """Z-scores from the median and MAD, so outliers do not hide themselves."""
    median = np.nanmedian(values)
    mad = np.nanmedian(np.abs(values - median)) * 1.4826
    return (values - median) / mad if mad > 0 else np.zeros_like(values)


def _grouped_z(values: np.ndarray, group: np.ndarray) -> np.ndarray:
    """Robust z-scores within ancestry groups.

    Group 0 (``"cohort"``: small groups, ``UNKNOWN``, or no ancestry) is
    scored against every sample; other groups against their own members.
    See :func:`vcq.scan.ancestry.groups`.
    """
    z = _robust_z(values)
    for g in np.unique(group):
        if g == 0:
            continue
        members = group == g
        z[members] = _robust_z(values[members])
    return z


def _relatedness_and_ancestry(
    vcf: str, samples: list[str], ped_path: str | None, genome: GenomeConfig, chroms: list[str] | None
) -> tuple[PedigreeCheck, anc.AncestryResult]:
    """Relatedness and ancestry from one read of the reference sites; each skipped with a reason when it cannot run.

    Genotypes below a depth of :data:`MIN_RELATEDNESS_DEPTH` are read as
    missing for both (docs/decisions/0014-own-relatedness.md).
    """
    reference = anc.load_reference(genome.name)
    if reference is None:
        if genome.name not in anc.SITE_LISTS:
            reason = f"the reference sites cover human GRCh37/GRCh38 only, not build {genome.name!r}"
        else:
            reason = "the 1000 Genomes reference panel (shipped with peddy) is not installed"
        return PedigreeCheck.skipped(reason), anc.AncestryResult.skipped(reason)
    keep = np.ones(len(reference.sites), dtype=bool)
    if chroms is not None:
        wanted = {c.removeprefix("chr") for c in chroms}
        keep = np.array([site.split(":", 1)[0] in wanted for site in reference.sites])
    found = np.zeros(len(reference.sites), dtype=bool)
    if keep.sum() < anc.MIN_SITES:  # not worth reading: too few sites can be present
        reason = (
            f"only {int(keep.sum())} of the {len(reference.sites)} reference sites lie on "
            f"{', '.join(chroms or [])} (need {anc.MIN_SITES}); relatedness and ancestry need genome-wide data"
        )
        return PedigreeCheck.skipped(reason), anc.AncestryResult.skipped(reason)
    subset = [site for site, k in zip(reference.sites, keep) if k]
    found_subset, genotypes = reader.genotypes_at(vcf, subset, min_depth=MIN_RELATEDNESS_DEPTH)
    found[np.flatnonzero(keep)[found_subset]] = True
    ancestry = anc.project(samples, genotypes, found, reference)
    # Heterozygosity at the reference sites differs by ancestry, so excess
    # heterozygosity is judged within ancestry groups.
    group, group_names = anc.groups(ancestry, len(samples), _MIN_OUTLIER_SAMPLES)
    return relatedness_check(samples, genotypes, ped_path, group, group_names), ancestry


def _with_sex_check(check: PedigreeCheck, ped: Pedigree, counters: Counters) -> PedigreeCheck:
    """``check`` with its sex-check rows, from the scan's non-PAR X genotypes."""
    rows = sex_check(ped.samples, ped.sex, counters.x_het, counters.x_homalt)
    notes = check.notes
    if all(r["predicted_sex"] == "unknown" for r in rows):
        notes = (*notes, "sex check found too few non-PAR X genotypes to call sex")
    return replace(check, sex=tuple(rows), notes=notes)


def _spectrum(ped: Pedigree, check: PedigreeCheck, ancestry: anc.AncestryResult) -> tuple[Pedigree, dict]:
    """Prune close relatives from the carrier spectrum (docs/decisions/0012).

    Returns the pedigree with its spectrum set, and the record shown in the
    report: how many founders entered, which were pruned, and why nothing
    was pruned when relatedness did not run.
    """
    record = {"n_founders": ped.n_founders, "pruned": []}
    if check.status != "ok":
        return ped, {**record, "status": "not pruned", "reason": f"relatedness not checked: {check.reason}",
                     "n_samples": ped.n_founders}
    missing = ancestry.missing if ancestry.missing is not None else np.zeros(len(ped.samples), dtype=np.int64)
    mask, pruned = spectrum_set(ped.samples, check.pairs, missing, ped.founders)
    ped = replace(ped, spectrum=mask)
    return ped, {**record, "status": "pruned", "reason": "", "n_samples": ped.n_spectrum, "pruned": pruned,
                 "missing_from": "ancestry sites" if ancestry.missing is not None else "none (ties by sample order)"}


def _relatives(
    ped: Pedigree, check: PedigreeCheck, ancestry: anc.AncestryResult
) -> tuple[Pedigree, tuple[dict, ...]]:
    """Close-relative pairs for rare-variant sharing, from relatedness and the pedigree.

    Each pair records whose allele frequency gives its background sharing
    (:func:`vcq.scan.sketch.sharing_background`), as two-item lists by
    direction: ``background`` (an ancestry label, or ``None`` for everyone
    outside the pair's family) and ``n_background``, the samples in it.
    """
    judged = check.pairs if check.status == "ok" else ()
    pairs = relative_pairs(ped.samples, judged, ped.trios)
    triples = tuple((p["a"], p["b"], p["relationship"]) for p in pairs)
    labels = np.array(ancestry.label) if ancestry.status == "ok" else None
    reference, n = sharing_background(families(len(ped.samples), triples), triples, labels)
    rows = tuple({**p, "background": ref, "n_background": size}
                 for p, ref, size in zip(pairs, reference.tolist(), n.tolist()))
    return replace(ped, relatives=triples, labels=labels), rows


def _strata(
    ped: Pedigree, ancestry: anc.AncestryResult, provider
) -> tuple[Pedigree, object, str, dict]:
    """Carrier-spectrum strata from ancestry labels, and a gnomAD bundle's weights.

    Each ancestry label present in the spectrum set becomes a stratum of
    ``carrier_hist``. With a gnomAD bundle, labels map to gnomAD groups
    (:data:`vcq.expectations.gnomad.LABEL_TO_GROUP`); the bundle is
    re-weighted by the covered labels' counts, and the ``"covered"`` stratum
    (those samples only) is what the expectations describe. AMR, UNKNOWN,
    and labels whose group the bundle lacks are left out and counted.
    Without ancestry the bundle keeps the weights it was built with.

    Returns
    -------
    pedigree, provider, stratum, record
        The pedigree with ``strata`` set, the (re-weighted) provider, the
        stratum the provider describes, and the record for the report.
    """
    from vcq.expectations.gnomad import GnomadProvider, ancestry_mix
    from vcq.scan.counters import ALL, COVERED

    gnomad = isinstance(provider, GnomadProvider)
    record: dict = {"stratum": ALL}
    if gnomad:
        record.update(weights=dict(provider.meta["weights"]), weights_source="bundle")
    if ancestry.status != "ok":
        if gnomad:
            record["weights_reason"] = f"ancestry not inferred: {ancestry.reason}"
        return ped, provider, ALL, record
    labels = np.array(ancestry.label)
    members = ped.spectrum_mask
    strata = {lab: labels == lab for lab in sorted(set(labels[members]))}
    record["strata"] = {lab: int((mask & members).sum()) for lab, mask in strata.items()}
    if not gnomad:
        return replace(ped, strata=strata), provider, ALL, record
    mix = ancestry_mix(labels[members], provider.groups)
    covered = np.isin(labels, list(mix["covered"]))
    strata[COVERED] = covered
    record.update(stratum=COVERED, covered=mix["covered"], not_covered=mix["not_covered"],
                  label_to_group=mix["label_to_group"])
    if mix["weights"]:
        provider = provider.with_weights(mix["weights"])
        record.update(weights=dict(provider.meta["weights"]), weights_source="ancestry labels")
    else:
        record["weights_reason"] = "no sample in the spectrum set has an ancestry the bundle covers"
    return replace(ped, strata=strata), provider, COVERED, record


def _sample_table(
    c: Counters, ped: Pedigree, autosome_mb: float, ancestry: anc.AncestryResult | None = None,
    novelty: bool = False,
) -> list[dict]:
    """Per-sample metrics with outlier flags (robust |z| above 4).

    Outlier flags are only computed once the cohort has at least
    :data:`_MIN_OUTLIER_SAMPLES` samples; smaller cohorts flag nothing,
    because robust z-scores on a handful of samples are noise.

    Heterozygosity, and so variant counts, differ by ancestry, so each
    sample is scored against others of its predicted super-population when
    that group has at least :data:`_MIN_OUTLIER_SAMPLES` members, and
    against the whole cohort otherwise (``outlier_reference``).

    With ``novelty`` (a gnomAD bundle with variant positions), each row also
    has ``novel_per_mb``, autosomal non-reference calls per Mb at variants
    absent from gnomAD, and a sample far from its group is flagged ``novel``.
    """
    flag_outliers = len(ped.samples) >= _MIN_OUTLIER_SAMPLES
    nonref = c.het + c.homalt
    nonref_per_mb = nonref / autosome_mb if autosome_mb > 0 else np.zeros_like(nonref, dtype=float)
    het_hom = c.het / np.maximum(1, c.homalt)
    titv = c.ti / np.maximum(1, c.tv)
    bins = (np.arange(c.ab_bins) + 0.5) / c.ab_bins
    ab_mean = (c.common_ab * bins).sum(axis=1) / np.maximum(1, c.common_ab.sum(axis=1))
    group, group_names = anc.groups(ancestry, len(ped.samples), _MIN_OUTLIER_SAMPLES)
    z = {"nonref": _grouped_z(nonref_per_mb, group), "het_hom": _grouped_z(het_hom, group),
         "titv": _grouped_z(titv, group)}
    novel_per_mb = c.novel / autosome_mb if autosome_mb > 0 else np.zeros_like(c.novel, dtype=float)
    if novelty:
        z["novel"] = _grouped_z(novel_per_mb, group)
    labels = ancestry.label if ancestry is not None and ancestry.status == "ok" else None
    rows = []
    for i, name in enumerate(ped.samples):
        flags = [k for k, v in z.items() if abs(v[i]) > 4] if flag_outliers else []
        rows.append({
            "sample": name,
            "sex": {MALE: "male", 2: "female"}.get(int(ped.sex[i]), "unknown"),
            "founder": bool(ped.founders[i]),
            "nonref_per_mb": round(float(nonref_per_mb[i]), 2),
            "het": int(c.het[i]), "hom_alt": int(c.homalt[i]),
            "het_hom_ratio": round(float(het_hom[i]), 3),
            "titv": round(float(titv[i]), 3),
            "singletons": int(c.single[i]),
            "x_het": int(c.x_het[i]),
            "mean_het_allele_fraction": round(float(ab_mean[i]), 3) if c.has_ad else None,
            "missing": int(c.missing[i]),
            "outlier": ",".join(flags),
            "ancestry": labels[i] if labels else None,
            "ancestry_probability": round(float(ancestry.probability[i]), 3) if labels else None,
            "outlier_reference": group_names[group[i]],
        })
        if novelty:
            rows[-1]["novel_per_mb"] = round(float(novel_per_mb[i]), 3)
    return rows


def _novel_classes(
    sites: list[tuple[NovelSite, str]],
    provider: ExpectationProvider | None,
    targets: Territory | None,
    n_samples: int,
) -> tuple[list[dict], dict]:
    """Classify gnomAD-absent sites (:func:`vcq.novel.classify`) and summarize the main slice.

    ``sites`` are ``(NovelSite, slice)`` pairs, both slices together so a
    split variant straddling a region edge still finds its neighbour.
    ``targets`` are the unpadded capture targets on exomes, else ``None``.
    Returns the rows for ``novel_sites.tsv`` and the ``novel`` block.
    """
    from vcq.expectations.gnomad import GnomadProvider

    gnomad = isinstance(provider, GnomadProvider)
    rows = classify(sites, provider.gnomad_within if gnomad else None, targets)
    return rows, summarize(rows, n_samples, neighbourhood_checked=gnomad and provider.has_occupancy)


def _novelty(
    c: Counters,
    ped: Pedigree,
    autosome_mb: float,
    provider,
    ancestry: anc.AncestryResult,
    difficult: Counters | None = None,
) -> dict:
    """Observed against expected calls at variants absent from the gnomAD bundle.

    ``expected_per_mb`` is the bundle's leave-one-out expectation for one
    person of its (ancestry-weighted) mix; ``observed_median_per_mb`` is the
    median over the samples that mix describes: those whose ancestry label
    maps to a bundle group, or every sample when ancestry is unknown.
    Observed above expected points at false positives, which are mostly
    novel, or at ancestry gnomAD does not represent. A diagnostic, not an
    estimate of a rate.

    Everything is over the main slice ``c``, except
    ``n_novel_sites_difficult``: the novel variants in ``difficult`` (the
    difficult slice's counters), which ``novel_sites.tsv`` also lists; 0
    without the split.
    """
    from vcq.expectations.gnomad import LABEL_TO_GROUP

    per_mb = c.novel / autosome_mb if autosome_mb > 0 else np.zeros(len(ped.samples))
    labels = np.asarray(ancestry.label) if ancestry.status == "ok" else None
    if labels is not None:
        covered = np.array([LABEL_TO_GROUP.get(str(x)) in provider.groups for x in labels])
    else:
        covered = np.ones(len(ped.samples), dtype=bool)
    expected = provider.novel_per_mb
    observed = float(np.median(per_mb[covered])) if covered.any() else None
    by_label = {}
    if labels is not None:
        for label in sorted(set(labels.tolist())):
            by_label[label] = round(float(np.median(per_mb[labels == label])), 3)
    return {
        "expected_per_mb": expected,
        "observed_median_per_mb": observed,
        "excess_per_mb": observed - expected if observed is not None and expected is not None else None,
        "observed_median_by_label": by_label,
        "n_samples_compared": int(covered.sum()),
        "n_novel_sites": len(c.novel_sites),
        "n_novel_sites_difficult": len(difficult.novel_sites) if difficult is not None else 0,
        "n_novel_calls": int(c.novel.sum()),
        "n_known_variants": provider.n_known(),
    }


def jackknife_rate(counts: dict[str, np.ndarray], lengths_mb: dict[str, float]) -> tuple[np.ndarray, np.ndarray]:
    """Per-sample rate per Mb, and its delete-one-contig jackknife standard error.

    Parameters
    ----------
    counts
        Contig to per-sample counts, each shape ``(n_samples,)``.
    lengths_mb
        Contig to length in Mb; contigs without a length are ignored.

    Returns
    -------
    rate, se
        Shape ``(n_samples,)`` each. ``se`` is NaN with fewer than three
        contigs, where a jackknife says nothing.
    """
    names = [k for k in counts if lengths_mb.get(k, 0) > 0]
    if not names:
        return np.array([]), np.array([])
    h = np.stack([counts[k] for k in names]).astype(float)  # (contigs, samples)
    length = np.array([lengths_mb[k] for k in names])
    rate = h.sum(axis=0) / length.sum()
    g = len(names)
    if g < 3:
        return rate, np.full_like(rate, np.nan)
    loo = (h.sum(axis=0)[None, :] - h) / (length.sum() - length)[:, None]
    se = np.sqrt((g - 1) / g * ((loo - loo.mean(axis=0)) ** 2).sum(axis=0))
    return rate, se


def _with_expectations(rows: list[dict], c: Counters, lengths: dict[str, int], genome: GenomeConfig, provider,
                       ancestry: anc.AncestryResult) -> list[dict]:
    """Add each sample's expected het and hom-alt counts for its ancestry, and the residuals.

    Only with a gnomAD bundle and an ancestry label that maps to one of its
    groups (docs/design/popgen-expectations.md, per-sample expectation).
    The residual is standardized by a delete-one-contig jackknife of the
    sample's own rate. No inbreeding term: long runs of homozygosity show
    as low het and high hom-alt with a normal singleton count.

    ``lengths`` is territory bp per contig (``Territory.lengths``).
    """
    from vcq.expectations.gnomad import LABEL_TO_GROUP, GnomadProvider

    keys = ("expectation_group", "het_per_mb", "expected_het_per_mb", "het_residual_z",
            "homalt_per_mb", "expected_homalt_per_mb", "homalt_residual_z")
    for row in rows:
        row.update(dict.fromkeys(keys))
    if not isinstance(provider, GnomadProvider) or ancestry.status != "ok":
        return rows
    lengths_mb = {k: lengths.get(k, 0) / 1e6 for k in c.chrom_het if not genome.is_x(k)}
    het, het_se = jackknife_rate(c.chrom_het, lengths_mb)
    hom, hom_se = jackknife_rate(c.chrom_homalt, lengths_mb)
    if not len(het):
        return rows
    expected = provider.genotypes_by_group()
    for i, row in enumerate(rows):
        group = LABEL_TO_GROUP.get(ancestry.label[i])
        if group not in expected:
            continue
        e_het, e_hom = expected[group]["het"], expected[group]["homalt"]
        row.update(
            expectation_group=group,
            het_per_mb=round(float(het[i]), 3), expected_het_per_mb=round(e_het, 3),
            het_residual_z=_z(het[i] - e_het, het_se[i]),
            homalt_per_mb=round(float(hom[i]), 3), expected_homalt_per_mb=round(e_hom, 3),
            homalt_residual_z=_z(hom[i] - e_hom, hom_se[i]),
        )
    return rows


def _z(diff: float, se: float) -> float | None:
    return round(float(diff / se), 2) if np.isfinite(se) and se > 0 else None


def _chromosome_table(
    c: Counters, ped: Pedigree, lengths: dict[str, int], genome: GenomeConfig, provider,
    ancestry: anc.AncestryResult | None = None,
    gnomad_status: bool = False,
) -> dict:
    """Observed over expected non-reference counts per sample and chromosome.

    ``lengths`` is the run's territory bp per contig with sites
    (``Territory.lengths``): whole contigs for a genome, target bases for an
    exome; contigs absent from it are left out. Each autosome has its own
    expectation, because chromosomes differ in GC, gene density and
    selection (docs/decisions/0022):

    * with a gnomAD bundle that keeps per-contig sums, gnomAD's density on
      that chromosome over the same territory, for the sample's own gnomAD
      group when its ancestry label maps to one, else for the run's mix;
    * otherwise the median density on that chromosome of the sample's
      ancestry group (the whole cohort for groups under 10).

    Observed and expected use the same territory, so the chromosome's length
    cancels in the ratio. X is compared with the median of the same sex.

    With ``gnomad_status`` (a version 6 gnomAD bundle, whose filtered
    variants the scan looked up), ``gnomad_status`` in the result gives,
    per chromosome, the share of the cohort's non-reference calls at
    variants gnomAD passed, at variants it filtered, and at variants it
    lacks. gnomAD's expectation counts PASS variants only, so a hot column
    driven by the last two is calls where gnomAD's own QC failed or that it
    never saw (segmental duplications, paralogs, reference artefacts).
    ``ratio_pass`` then repeats ``ratio`` with those calls left out of each
    sample's count, so it compares like with like (X: against the same
    sex's median at PASS variants); it is ``None`` without
    ``gnomad_status`` (docs/decisions/0025).
    """
    n_samples = len(ped.samples)
    names = [n for n in c.chrom_nonref if lengths.get(n, 0) > 0]
    density = {n: c.chrom_nonref[n] / (lengths[n] / 1e6) for n in names}
    autosomes = [n for n in names if not genome.is_x(n)]
    by_contig = provider.nonref_per_mb_by_contig() if hasattr(provider, "nonref_per_mb_by_contig") else None
    use_bundle = by_contig is not None and bool(autosomes) and all(core_name(n) in by_contig for n in autosomes)

    expected = np.zeros((len(autosomes), n_samples))  # per autosome and sample, per Mb
    by_group: dict[str, dict[str, float]] = {}
    if use_bundle:
        from vcq.expectations.gnomad import LABEL_TO_GROUP

        expected[:] = np.array([by_contig[core_name(n)] for n in autosomes])[:, None]
        by_group["cohort"] = {n: by_contig[core_name(n)] for n in autosomes}
        labels = np.array(ancestry.label) if ancestry is not None and ancestry.status == "ok" else None
        if labels is not None:
            for label in sorted(set(labels.tolist())):
                gnomad_group = LABEL_TO_GROUP.get(label)
                if gnomad_group not in provider.groups:
                    continue  # admixed or unknown: the run's mix stands
                own = provider.nonref_per_mb_by_contig(gnomad_group)
                expected[:, labels == label] = np.array([own[core_name(n)] for n in autosomes])[:, None]
                by_group[label] = {n: own[core_name(n)] for n in autosomes}
    else:
        group, group_names = anc.groups(ancestry, n_samples, _MIN_OUTLIER_SAMPLES)
        for i, n in enumerate(autosomes):
            expected[i] = float(np.median(density[n]))
        by_group["cohort"] = {n: float(np.median(density[n])) for n in autosomes}
        for g in np.unique(group):
            if g == 0:
                continue
            members = group == g
            medians = {n: float(np.median(density[n][members])) for n in autosomes}
            for i, n in enumerate(autosomes):
                expected[i, members] = medians[n]
            by_group[group_names[g]] = medians

    def ratios(density: dict[str, np.ndarray]) -> list[list[float]]:
        rows = []
        for n in names:
            if genome.is_x(n):
                row = np.ones(n_samples)
                for sex in np.unique(ped.sex):
                    mask = ped.sex == sex
                    row[mask] = density[n][mask] / max(1e-9, np.median(density[n][mask]))
            else:
                exp = expected[autosomes.index(n)]
                row = np.divide(density[n], exp, out=np.zeros(n_samples), where=exp > 0)
            rows.append(np.round(row, 3).tolist())
        return rows

    ratio = ratios(density)
    # gnomAD's expectation sums its PASS variants only, so counting every call
    # against it reads calls at variants gnomAD filtered or lacks as excess.
    ratio_pass = None
    if gnomad_status:
        empty = np.zeros(n_samples)
        ratio_pass = ratios({
            n: (c.chrom_nonref[n] - c.chrom_gnomad_filtered.get(n, empty) - c.chrom_novel.get(n, empty))
            / (lengths[n] / 1e6)
            for n in names
        })
    if use_bundle:
        reference = "gnomAD per chromosome"
    elif provider is not None:
        reference = "ancestry-group median per chromosome (the bundle has no per-chromosome sums)"
    else:
        reference = "ancestry-group median per chromosome"
    status = None
    if gnomad_status:
        status = {}
        for n in names:
            calls = int(c.chrom_nonref[n].sum())
            filtered = int(c.chrom_gnomad_filtered[n].sum()) if n in c.chrom_gnomad_filtered else 0
            absent = int(c.chrom_novel[n].sum()) if n in c.chrom_novel else 0
            share = (lambda x: round(x / calls, 4)) if calls else (lambda x: None)
            status[n] = {"calls": calls, "pass": share(calls - filtered - absent),
                         "filtered": share(filtered), "absent": share(absent)}
    return {"names": names, "samples": list(ped.samples), "ratio": ratio, "ratio_pass": ratio_pass,
            "expected_per_mb": {k: round(v, 3) for k, v in by_group.get("cohort", {}).items()},
            "reference": reference,
            "expected_by_group": {g: {k: round(v, 3) for k, v in d.items()} for g, d in by_group.items()},
            "gnomad_status": status}


def _assay_checks(
    c: Counters, territory: Territory, assay: str, n_difficult_sites: int = 0
) -> tuple[float | None, float | None]:
    """Off-target share (None for a genome) and 1-kb bin occupancy (None for an exome); warns on oddities.

    ``c`` is the main slice; ``n_difficult_sites`` counts the on-target
    records in difficult regions, which belong in the off-target share's
    denominator. Occupancy is over the main slice and its territory.
    """
    total = c.n_sites + n_difficult_sites + c.n_off_target
    off = c.n_off_target / total if assay == "exome" and total else None
    # Territory bp includes PAR, matching the bins counted; whole contigs for a genome run.
    kb = sum(int((iv[:, 1] - iv[:, 0] + 1).sum()) for iv in territory.intervals.values()) / 1000
    occupancy = c.occupied_kb() / kb if kb > 0 and assay != "exome" else None
    if assay == "exome":
        if off is not None and off > OFF_TARGET_WARN:
            warnings.warn(
                f"vcq: {off:.0%} of records are outside the targets ({c.n_off_target} records); "
                "check that --targets is the capture kit used, or increase --padding",
                stacklevel=3,
            )
    elif occupancy is not None and c.n_sites >= MIN_ASSAY_SITES and occupancy < EXOME_OCCUPANCY:
        warnings.warn(
            f"vcq: records occupy only {occupancy:.1%} of 1-kb bins, as in an exome; "
            "rerun with --assay exome --targets BED",
            stacklevel=3,
        )
    return off, occupancy


def _window_flag(ratio: float | None) -> str:
    """``dropout`` below 0.6, ``excess`` above 1.6, else empty."""
    if ratio is None:
        return ""
    return "dropout" if ratio < 0.6 else ("excess" if ratio > 1.6 else "")


def _window_table(
    c: Counters, config: RunConfig, provider, territory: Territory | None = None,
    n_samples: int = 0, sampled: bool = False,
) -> tuple[list[dict], str]:
    """Non-reference genotype density per window, against an expectation.

    With a gnomAD bundle that keeps per-window sums (version 7), a run that
    scanned every window, and a window size that is a multiple of the
    bundle's bin, each window's calls per person (``nonref_genotypes /
    n_samples``) are divided by gnomAD's expected non-reference genotypes
    per person in the same window over the same territory, for the run's
    ancestry mix (docs/decisions/0023). Otherwise each window's density is
    divided by the median window's: per target base on an exome, per window
    on a genome. Windows below 0.6 are flagged as dropout, above 1.6 as
    excess. Exome windows with fewer than ``MIN_WINDOW_TARGET_BP`` target
    bases are left out, and rows gain ``target_bp``.

    With difficult regions set aside (``config.difficult``), ``territory``
    is the main slice's. Genome windows are then also divided by their
    main bases, left out below ``MIN_WINDOW_TARGET_BP`` of them, and rows
    gain ``main_bp``; an exome's ``target_bp`` is its main target bases.

    When ``config.known`` records gnomAD's filtered variants, rows also give the share of the
    window's calls at variants gnomAD filtered (``filtered``) and at
    variants it lacks (``absent``). Against gnomAD, they then also give
    ``ratio_pass`` and ``flag_pass``: the same with those calls left out,
    since gnomAD's expectation counts its PASS variants only
    (docs/decisions/0025). ``regions.bed`` uses these when present.

    Against gnomAD, a window with no record at all is listed too, with zero
    calls and so flagged as dropout, when gnomAD expects at least
    :data:`MIN_EMPTY_WINDOW_CALLS` per person there and its chromosome has
    records elsewhere (docs/decisions/0037). Without that expectation a
    lost region cannot be told from an assembly gap, and is left out.

    Returns
    -------
    rows, reference
        One dict per window, and the name of the expectation used.
    """
    exome = territory is not None and territory.assay == "exome"
    # A window that is mostly difficult holds few main bases, so its count is
    # read per main base, as an exome window's is per target base.
    per_base = exome or (territory is not None and config.difficult is not None)
    expected = None
    if not sampled and n_samples > 0 and hasattr(provider, "nonref_by_window"):
        expected = provider.nonref_by_window(config.window)
    observed = dict(c.window_counts)
    if expected is not None:
        # A window that lost every record leaves nothing to count. gnomAD says
        # it should have had calls, so it is a row of zeros, not a gap.
        names = {core_name(chrom): chrom for chrom, _ in observed if not config.genome.is_x(chrom)}
        for (core, idx), calls in expected.items():
            if core in names and calls >= MIN_EMPTY_WINDOW_CALLS:
                observed.setdefault((names[core], idx), np.zeros(4, dtype=np.int64))
    keys = sorted(observed)
    target_bp = {}
    if per_base:
        target_bp = {(chrom, idx): territory.bases(chrom, idx * config.window + 1, (idx + 1) * config.window)
                     for chrom, idx in keys}
        keys = [k for k in keys if target_bp[k] >= MIN_WINDOW_TARGET_BP]
    counts = np.array([observed[k][1] for k in keys], dtype=float)
    if expected is not None:
        reference = "gnomAD per window"
        exp = np.array([expected.get((core_name(chrom), idx), 0.0) for chrom, idx in keys])
        ratio = np.divide(counts / n_samples, exp, out=np.full(len(keys), np.nan), where=exp > 0)
    else:
        reference = "median window"
        density = counts / np.array([target_bp[k] for k in keys], dtype=float) if per_base else counts
        median = float(np.median(density)) if len(density) else 0.0
        ratio = density / median if median else np.zeros(len(keys))
    status = config.known is not None and config.known.has_filtered
    rows = []
    for i, key in enumerate(keys):
        chrom, idx = key
        window = observed[key]
        r = None if np.isnan(ratio[i]) else round(float(ratio[i]), 3)
        row = {"chrom": chrom, "start": idx * config.window, "end": (idx + 1) * config.window,
               "sites": int(window[0]),
               "nonref_genotypes": int(counts[i]), "ratio": r, "flag": _window_flag(r)}
        if expected is not None:
            row["expected_per_person"] = float(f"{exp[i]:.4g}")
            row["observed_per_person"] = float(f"{counts[i] / n_samples:.4g}")
        if status and len(window) > 3:
            row["filtered"] = round(float(window[2] / counts[i]), 4) if counts[i] else None
            row["absent"] = round(float(window[3] / counts[i]), 4) if counts[i] else None
            if expected is not None:
                # gnomAD's expectation sums its PASS variants only (decision 0025).
                at_pass = (counts[i] - window[2] - window[3]) / n_samples
                rp = round(float(at_pass / exp[i]), 3) if exp[i] > 0 else None
                row["ratio_pass"], row["flag_pass"] = rp, _window_flag(rp)
        if per_base:
            row["target_bp" if exome else "main_bp"] = int(target_bp[key])
        rows.append(row)
    return rows, reference
