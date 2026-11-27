"""The public entry points: :func:`run` and :func:`compare`.

The command line is a thin wrapper over these two functions, so anything it
does can be done from Python.

The flow of a run, top to bottom:

1. read sample names and the pedigree (:mod:`vcq.scan.sketch`),
2. scan the VCF once into counters (:mod:`vcq.scan`),
3. hand the counters to every estimator (:mod:`vcq.estimators`),
4. pool the estimates into a score (:mod:`vcq.scoring`),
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

from vcq import __version__
from vcq.config import BUILDS, GenomeConfig, RunConfig, UsageError, core_name
from vcq.estimators.base import MISSING_AS_UNKNOWN, Context, Estimate, Skipped, all_estimators
from vcq.expectations.base import check_bundle, load_provider
from vcq.results import Comparison, RunResult
from vcq.scan import ancestry as anc
from vcq.scan import input_type as input_kind
from vcq.scan import reader, scan
from vcq.scan.counters import Accumulator, ControlSet, Counters
from vcq.scan.plan import Region, block_mb, plan_windows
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
    spectrum_set,
)
from vcq.scan.territory import Territory
from vcq.scoring import SCORE_VERSION, score
from vcq.scoring.compare import REPLICATES, BootstrapInput
from vcq.scoring.fit import assess

#: Target number of genomic blocks for the comparison bootstrap.
BOOTSTRAP_BLOCKS = 100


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
        reports bounded estimates and a score range with a lowered grade.
        The decision and its evidence are in ``RunResult.input``.
    assay
        ``"genome"`` (the default) measures every rate over the contigs that
        produced sites. ``"exome"`` measures them over the capture targets
        in ``targets``: sites outside them are dropped and counted
        (``meta["n_off_target"]``), and every per-Mb denominator, the
        chromosome table and the comparison blocks use target bases.
    targets
        Capture-target BED; required with ``assay="exome"``, rejected with
        ``"genome"``. Matched to the VCF with or without ``chr``.
    padding
        Bases added to each end of every target before merging (default 50).

    Returns
    -------
    RunResult
        Score, estimates, per-sample metrics, and everything the report shows.

    Raises
    ------
    ValueError
        If ``chroms`` names a contig the VCF header does not declare, or one
        the build always excludes (Y, the mitochondrion).
    UsageError
        For an inconsistent ``assay``/``targets``/``padding``/``mode``
        (:func:`check_assay`), a malformed BED, or targets that share no
        contig with the VCF.
    """
    return _run(vcf, build=build, pedigree=pedigree, controls=controls, bundle=bundle,
                threads=threads, label=label, truth=truth, window=window, mode=mode,
                windows=windows, seed=seed, max_related_samples=max_related_samples,
                chroms=chroms, peddy=peddy, input_type=input_type,
                assay=assay, targets=targets, padding=padding)


def _run(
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
    block_size: int | None = None,
) -> RunResult:
    """:func:`run`, optionally keeping per-block counters for the bootstrap.

    With ``block_size`` (base pairs), the scan keeps one ``Counters`` per
    genomic block and the result carries a
    :class:`~vcq.scoring.compare.BootstrapInput` in ``_extra["bootstrap"]``.
    """
    check_assay(assay, targets, padding, mode)
    started = time.time()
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
    provider = load_provider(bundle) if bundle else None
    if provider is not None:
        # Before relatedness and the scan: a mismatched bundle should not cost a full scan.
        check_bundle(provider.meta, config.targets if assay == "exome" else Territory.from_regions([], config.genome))
        if getattr(provider, "known", None) is not None:
            # The scan marks each variant as in the bundle's panel or novel.
            config = replace(config, known=provider.known)
    samples = reader.sample_names(vcf)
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
        check, ancestry = _relatedness_and_ancestry(vcf, samples, pedigree, config.genome, chroms)
    n_trios_listed = int(len(ped.trios))
    ped, applied = apply_check(ped, check)
    # Close relatives leave the carrier spectrum before the scan fills it.
    ped, spectrum = _spectrum(ped, check, ancestry)
    ped, relatives = _relatives(ped, check)
    control_set = ControlSet.from_tsv(controls, samples) if controls else None
    # Ancestry labels split the carrier spectrum and weight a gnomAD bundle.
    ped, provider, stratum, mix = _strata(ped, ancestry, provider)
    spectrum = {**spectrum, **mix}
    detection = _detect_input(vcf, ped, config, input_type)
    config = replace(config, input_type=detection.input_type)

    sampled = mode in ("sketch", "quick")
    default_windows = {"sketch": 30, "quick": 300}
    if sampled:
        budget = windows if windows is not None else default_windows[mode]
        plan = plan_windows(reader.contig_names(vcf), reader.contig_lengths(vcf),
                            config.genome, mode, budget, config.window, seed, chroms)
        result = scan(vcf, ped, config, control_set,
                      regions=[f"{c}:{s}-{e}" for c, s, e in plan], chroms=chroms,
                      block_size=block_size)
        counters = result.counters
        territory = Territory.from_regions(plan, config.genome)
        windows_scanned, windows_total = len(plan), _total_windows(vcf, config, chroms)
    else:
        result = scan(vcf, ped, config, control_set, chroms=chroms, block_size=block_size)
        counters = result.counters
        windows_scanned = windows_total = 0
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
    autosome_mb, x_mb = territory.autosome_mb, territory.x_mb
    off_target_fraction, kb_occupancy = _assay_checks(counters, territory, assay)
    # Territory bp per contig with sites: the chromosome and per-sample tables' denominators.
    # Sampled genome modes keep whole-contig lengths on purpose (spec: genome numbers unchanged).
    lengths = _contig_lengths(counters.chrom_nonref, result.contigs, config.genome) if sampled \
        else territory.lengths(counters.chrom_nonref)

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
                  input_type=detection.input_type, ancestry=labels, **context, territory=territory)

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
    overall, pooled = score(estimates, calls_per_mb, sampled=sampled, input_type=detection.input_type)
    extra = {"novel_sites": counters.novel_sites} if config.known is not None else {}
    if result.blocks is not None:
        extra["bootstrap"] = BootstrapInput(
            blocks=result.blocks,
            block_mb=block_mb(territory.spans(_contig_names(result.contigs, counters)), config.genome, block_size),
            block_size=block_size, pedigree=ped, config=config, estimates=estimates,
            expectations=provider, controls=control_set, control_obs=dict(counters.control_obs),
            context=context,
        )
    return RunResult(
        label=label or os.path.basename(vcf).split(".")[0],
        score=overall,
        estimates=estimates,
        skipped=skipped,
        pooled=pooled,
        samples=_with_expectations(
            _sample_table(counters, ped, autosome_mb, ancestry, novelty=config.known is not None),
            counters, lengths, config.genome, provider, ancestry,
        ),
        chromosomes=_chromosome_table(counters, ped, lengths, config.genome, provider, ancestry),
        windows=_window_table(counters, config, provider, territory),
        meta={
            "vcf": vcf, "build": build, "pedigree": pedigree, "controls": controls,
            "bundle": bundle, "n_samples": len(samples), "n_founders": ped.n_founders,
            "n_trios": int(len(ped.trios)), "n_trios_listed": n_trios_listed,
            "n_spectrum": ped.n_spectrum,
            "n_sites": counters.n_sites,
            "n_skipped_multiallelic": counters.n_skipped, "class_sites": dict(counters.class_sites),
            "autosome_mb": autosome_mb,
            "x_mb": x_mb,
            "assay": assay, "territory": territory.to_dict(), "n_off_target": counters.n_off_target,
            "off_target_fraction": off_target_fraction, "kb_occupancy": kb_occupancy,
            "mode": mode, "windows_scanned": windows_scanned, "windows_total": windows_total,
            "sampled_fraction": (windows_scanned / windows_total) if windows_total else 1.0,
            "seed": seed, "scanned_mb": autosome_mb, "chroms": chroms,
            "input_type": detection.input_type,
            "calls_per_mb": calls_per_mb, "has_ad": counters.has_ad,
            "singletons": ctx.singletons.to_dict(),
            "novelty": _novelty(counters, ped, autosome_mb, provider, ancestry) if config.known is not None
            else None,
            "seconds": round(time.time() - started, 2), "threads": threads,
            "vcq_version": __version__, "score_version": SCORE_VERSION,
        },
        truth=json.load(open(truth)) if truth else None,
        pedigree_check={**check.to_dict(), **applied},
        ancestry=ancestry.to_dict(),
        spectrum=spectrum,
        # Agreement describes the reading the reported value comes from; with
        # merged input both transmission readings would otherwise count twice.
        fit=assess([e for e in estimates if e.missing_as != MISSING_AS_UNKNOWN]),
        input=detection.to_dict(),
        _extra=extra,
    )


def compare(
    vcfs: dict[str, str],
    truths: dict[str, str] | None = None,
    replicates: int = REPLICATES,
    units: str = "both",
    **kwargs,
) -> Comparison:
    """Assess several callsets of the same samples and line them up.

    Every callset is scanned with the same genomic blocks, so that
    :meth:`Comparison.difference` can run a paired bootstrap when two
    callsets hold the same samples.

    Parameters
    ----------
    vcfs
        Label to VCF path.
    truths
        Optional label to truth JSON (simulated data only).
    replicates
        Bootstrap replicates for each pairwise difference.
    units
        What the paired bootstrap resamples: ``"both"`` (samples and genomic
        blocks), ``"blocks"``, or ``"samples"``.
    **kwargs
        Passed to :func:`run` for every callset (build, pedigree, ...).
        ``seed`` also seeds the comparison bootstrap.
    """
    truths = truths or {}
    if not vcfs:
        return Comparison([], replicates=replicates, seed=kwargs.get("seed", 0), units=units)
    genome = BUILDS[kwargs.get("build", "GRCh38")]
    first = next(iter(vcfs.values()))
    header = reader.contig_lengths(first)
    lengths = [
        header.get(c) or genome.reference_length(c)
        for c in reader.contig_names(first)
        if genome.analyzed(c) and (kwargs.get("chroms") is None or c in kwargs["chroms"])
    ]
    # One block size for every callset, so block keys line up across them.
    size = bootstrap_block_size(sum(lengths), kwargs.get("window", 1_000_000))
    results = [_run(path, label=label, truth=truths.get(label), block_size=size, **kwargs)
               for label, path in vcfs.items()]
    return Comparison(results, replicates=replicates, seed=kwargs.get("seed", 0), units=units)


def bootstrap_block_size(genome_bp: int, window: int, target: int = BOOTSTRAP_BLOCKS) -> int:
    """Block length for the comparison bootstrap: about ``target`` blocks.

    Blocks are a whole number of windows, at least one, so that blocks are
    long enough for linkage between them to be weak (about 30 Mb on a human
    genome) and numerous enough for a bootstrap.

    Parameters
    ----------
    genome_bp
        Total length of the contigs to be scanned, in base pairs.
    window
        Window size in base pairs.
    """
    per_block = max(1, genome_bp // max(1, target))
    return max(1, -(-per_block // window)) * window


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
MIN_WINDOW_TARGET_BP = 1000  # exome windows with fewer target bases are too noisy to rate


def _detect_input(vcf: str, ped: Pedigree, config: RunConfig, requested: str) -> input_kind.InputDetection:
    """Decide joint or merged from header hints and the first records."""
    hints = input_kind.header_hints(reader.header_lines(vcf))
    acc = Accumulator(ped, replace(config, input_type=input_kind.JOINT))
    with closing(reader.iter_sites(vcf)) as sites:
        for site in islice(sites, PRESCAN_RECORDS):
            acc.add(site)
    return input_kind.resolve(requested, input_kind.evidence(acc.counters), hints)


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


def _contig_names(header_lengths: dict[str, int], counters: Counters) -> list[str]:
    """Header contigs, then any contig with sites that the header does not declare."""
    return list(dict.fromkeys([*header_lengths, *counters.chrom_nonref]))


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
    from vcq.expectations.gnomad import build_provider

    check_assay(assay, targets, padding, "full")
    if build not in BUILDS:
        raise UsageError(f"unknown build {build!r}; use one of {', '.join(BUILDS)}")
    genome = BUILDS[build]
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

    def all_sites():
        for path in sites:
            mine = [name for core, (p, name) in owner.items() if p == path]
            regions = [f"{c}:{s}-{e}" for c, s, e in territory.spans(mine)]
            if regions:
                yield from reader.gnomad_sites(path, list(groups), regions=regions, field_format=field_format,
                                               filtered=True)

    provider = build_provider(all_sites(), weights=weights or {g: 1.0 for g in groups}, territory=territory,
                              min_people=min_people,
                              source="gnomAD sites: " + ", ".join(os.path.basename(p) for p in sites))
    provider.meta["contigs"] = names
    provider.meta["missing_contigs"] = [c for c in wanted if c not in owner]
    return provider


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


def _relatives(ped: Pedigree, check: PedigreeCheck) -> tuple[Pedigree, tuple[dict, ...]]:
    """Close-relative pairs for rare-variant sharing, from relatedness and the pedigree.

    Each pair records ``n_outside``, the samples outside the pair's family
    (:func:`vcq.scan.sketch.families`), against which background sharing is
    measured.
    """
    judged = check.pairs if check.status == "ok" else ()
    pairs = relative_pairs(ped.samples, judged, ped.trios)
    triples = tuple((p["a"], p["b"], p["relationship"]) for p in pairs)
    outside = len(ped.samples) - families(len(ped.samples), triples).sum(axis=1)
    rows = tuple({**p, "n_outside": int(n)} for p, n in zip(pairs, outside))
    return replace(ped, relatives=triples), rows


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


def _novelty(c: Counters, ped: Pedigree, autosome_mb: float, provider, ancestry: anc.AncestryResult) -> dict:
    """Observed against expected calls at variants absent from the gnomAD bundle.

    ``expected_per_mb`` is the bundle's leave-one-out expectation for one
    person of its (ancestry-weighted) mix; ``observed_median_per_mb`` is the
    median over the samples that mix describes: those whose ancestry label
    maps to a bundle group, or every sample when ancestry is unknown.
    Observed above expected points at false positives, which are mostly
    novel, or at ancestry gnomAD does not represent. A diagnostic, not an
    estimate: it does not enter the score.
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
        "n_novel_calls": int(c.novel.sum()),
        "n_known_variants": len(provider.known),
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
) -> dict:
    """Observed over expected non-reference counts per sample and chromosome.

    ``lengths`` is the run's territory bp per contig with sites
    (``Territory.lengths``): whole contigs for a genome, target bases for an
    exome; contigs absent from it are left out. Autosomes are compared
    with the bundle's expected density when a bundle is given, otherwise with
    the median of the sample's ancestry group (or of the whole cohort, as for
    the outlier flags), because variant density differs by ancestry. X is
    compared with the median of the same sex, because males and females
    differ there.
    """
    names = [n for n in c.chrom_nonref if lengths.get(n, 0) > 0]
    density = {n: c.chrom_nonref[n] / (lengths[n] / 1e6) for n in names}
    autosomes = [n for n in names if not genome.is_x(n)]
    if provider:
        expected = provider.nonref_per_mb()
    elif autosomes:
        expected = float(np.median([np.median(density[n]) for n in autosomes]))
    else:  # no scanned contig had a usable length
        expected = 0.0
    # Per-sample expected autosomal density: the bundle's, or the median of
    # the sample's ancestry group (group 0 uses the whole cohort).
    group, group_names = anc.groups(ancestry, len(ped.samples), _MIN_OUTLIER_SAMPLES)
    per_sample = np.full(len(ped.samples), expected, dtype=float)
    by_group = {"cohort": expected}
    if not provider and autosomes:
        for g in np.unique(group):
            if g == 0:
                continue
            members = group == g
            value = float(np.median([np.median(density[n][members]) for n in autosomes]))
            per_sample[members] = value
            by_group[group_names[g]] = value
    ratio = []
    for n in names:
        if genome.is_x(n):
            row = np.ones(len(ped.samples))
            for sex in np.unique(ped.sex):
                mask = ped.sex == sex
                row[mask] = density[n][mask] / max(1e-9, np.median(density[n][mask]))
        else:
            row = np.divide(density[n], per_sample, out=np.zeros(len(ped.samples)), where=per_sample > 0)
        ratio.append(np.round(row, 3).tolist())
    return {"names": names, "samples": list(ped.samples), "ratio": ratio,
            "expected_per_mb": expected,
            "reference": "bundle" if provider else "ancestry-group median",
            "expected_by_group": {k: round(v, 3) for k, v in by_group.items()}}


def _assay_checks(c: Counters, territory: Territory, assay: str) -> tuple[float | None, float | None]:
    """Off-target share (None for a genome) and 1-kb bin occupancy (None for an exome); warns on oddities."""
    total = c.n_sites + c.n_off_target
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


def _window_table(c: Counters, config: RunConfig, provider, territory: Territory | None = None) -> list[dict]:
    """Non-reference genotype density per window, relative to the median window.

    Genotype density (not site density) is used because a region where most
    genotypes are dropped still keeps its common sites. Windows below 0.6 of
    the median are flagged as dropout, above 1.6 as excess. For an exome
    territory each window's count is divided by its target bases first, windows
    with fewer than ``MIN_WINDOW_TARGET_BP`` are left out, and rows gain
    ``target_bp``.
    """
    exome = territory is not None and territory.assay == "exome"
    keys = sorted(c.window_counts)
    target_bp = {}
    if exome:
        target_bp = {(chrom, idx): territory.bases(chrom, idx * config.window + 1, (idx + 1) * config.window)
                     for chrom, idx in keys}
        keys = [k for k in keys if target_bp[k] >= MIN_WINDOW_TARGET_BP]
    counts = np.array([c.window_counts[k][1] for k in keys], dtype=float)
    density = counts / np.array([target_bp[k] for k in keys], dtype=float) if exome else counts
    median = float(np.median(density)) if len(density) else 0.0
    rows = []
    for key, count, d in zip(keys, counts, density):
        chrom, idx = key
        ratio = d / median if median else 0.0
        flag = "dropout" if ratio < 0.6 else ("excess" if ratio > 1.6 else "")
        row = {"chrom": chrom, "start": idx * config.window, "end": (idx + 1) * config.window,
               "sites": int(c.window_counts[key][0]),
               "nonref_genotypes": int(count), "ratio": round(float(ratio), 3), "flag": flag}
        if exome:
            row["target_bp"] = int(target_bp[key])
        rows.append(row)
    return rows
