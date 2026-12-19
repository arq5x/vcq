"""Result objects: the only thing the report and output files are built from.

A :class:`RunResult` is plain data. It serializes to JSON, and the HTML
report is rendered from that JSON alone, so a report can be rebuilt from a
saved run without touching the VCF.
"""

from __future__ import annotations

import csv
import json
import os
from dataclasses import dataclass, field

from vcq.estimators.base import Estimate, Quantity, Skipped
from vcq.novel import COLUMNS as NOVEL_COLUMNS
from vcq.scan.difficult import CATEGORIES

#: Version of the JSON written by :meth:`RunResult.to_dict`. Bump it when a
#: field is added, removed, or changes meaning. 2: ``pedigree_check``,
#: ``meta.n_trios_listed``, ``fit``, ``input``, ``ancestry``, and ``missing_as`` on
#: estimates and ``input_type``/``views`` on the score. 3: ``spectrum`` (the
#: samples the carrier spectrum counts, docs/decisions/0012, and with a gnomAD
#: bundle its ancestry weights and strata), ``meta.n_spectrum``, and per-sample
#: expectation fields (``expectation_group``, ``het_per_mb``,
#: ``expected_het_per_mb``, ``het_residual_z`` and the hom-alt equivalents).
#: 4: ``pedigree_check.excess_het``, the samples whose pairs were not judged
#: for relatedness (docs/decisions/0014). 5: ``meta.assay``, ``meta.territory``
#: (the territory rates are measured over, ``Territory.to_dict()``) and
#: ``meta.n_off_target``; for an exome, ``autosome_mb``/``x_mb`` and the
#: chromosome table are over target bases. 6: ``meta.novelty`` and the
#: samples' ``novel_per_mb`` (``None``/absent unless the bundle holds variant
#: positions). 7: ``meta.singletons``, the missing-singletons check
#: (``SingletonCheck.to_dict()``, docs/decisions/0018). 8: no summary score
#: (docs/decisions/0021): ``score``, ``pooled``, ``meta.score_version`` and
#: each estimate's ``pooled`` are removed. 9: the neutral constant-size
#: spectrum beside the expectation: ``neutral_per_mb`` and ``neutral_ratio``
#: in the spectrum estimate's details (and each ``by_label`` row), and
#: rarefaction's ``people`` (the samples its curves count), its ``neutral``
#: and ``private_neutral`` curves and ``neutral``
#: in each of its ``sfs`` bins.
#: The chromosome table's ``expected_per_mb`` and ``expected_by_group`` are
#: per chromosome (docs/decisions/0022). 10: the chromosome table's
#: ``gnomad_status``: per chromosome, ``calls`` and the shares at gnomAD
#: ``pass``, ``filtered`` and ``absent`` variants (``None`` unless the
#: bundle is version 6 or later). 11: the spectrum estimate's
#: ``details.curve``: sites per Mb per carrier count in log-spaced bins
#: (``carriers``, ``first``, ``last``, ``observed``, ``expected``,
#: ``fitted``, ``neutral``), for plotting. 12: windows against gnomAD
#: (docs/decisions/0023): ``meta.window_reference``; window rows gain
#: ``expected_per_person`` and ``observed_per_person`` (gnomAD reference),
#: ``filtered`` and ``absent`` (bundle version 6 or later); ``ratio`` may be
#: ``null`` where gnomAD expects nothing. 13: positive controls matched as
#: haplotypes (docs/decisions/0024): ``meta.reference``; control table rows
#: gain ``matched_as`` and ``nearby``; statuses ``detected, different
#: representation`` and ``reference differs``; the controls estimate's
#: details gain ``n_reference_differs`` and ``haplotype_matching``. 14: the
#: spectrum estimate's ``details.curve`` gains ``sites`` (observed sites per
#: bin) and ``total_sites``. 15: the chromosome table's ``ratio_pass``,
#: each sample's ratio with calls at variants gnomAD filtered or lacks left
#: out (``None`` unless the bundle is version 6 or later;
#: docs/decisions/0025). Window rows against gnomAD gain ``ratio_pass`` and
#: ``flag_pass`` (same condition), which ``regions.bed`` then uses. 16:
#: difficult regions set aside (docs/superpowers/specs/2026-12-18-difficult-regions-design.md):
#: the top-level ``difficult`` table (:func:`vcq.difficult_table.difficult_table`,
#: or ``{"status": "off: <reason>"}``), ``meta.difficult`` (status, regions
#: with their ``mb`` in the run's territory, fingerprints),
#: ``meta.territory``'s ``main_autosome_mb``, ``difficult_autosome_mb``,
#: ``main_x_mb`` and ``difficult_x_mb`` (X in full, PAR included), and each
#: ``meta.difficult`` region's ``territory_mb`` (all analysed contigs);
#: with the split on, every estimate and table is over the main slice;
#: ``meta.territory.fingerprint`` is then the main territory's and
#: ``meta.n_sites`` counts the main slice only (``meta.off_target_fraction``
#: still counts both slices); genome window rows gain ``main_bp`` and
#: windows with fewer than 5,000 main bases are dropped; the controls
#: estimate's details gain ``n_difficult`` and ``difficult_recall``, and its
#: table the status ``difficult region``; ``meta.novelty`` gains
#: ``n_novel_sites_difficult`` (its other counts are the main slice's) and
#: ``novel_sites.tsv`` a ``slice`` column (``main``, ``difficult``);
#: ``meta.bundle_unseen_contigs`` lists contigs a run scanned that its panel bundle did not.
#: 17 (additive; docs/superpowers/specs/2026-12-19-answer-first-design.md):
#: ``headline``, the run's answer in plain words (:func:`vcq.headline.build`:
#: ``precision``, ``recall``, ``spectrum``, ``not_measured``, ``cohort``,
#: ``red_flags``); ``novel``, gnomAD-absent sites and calls per sample by
#: likely cause (:func:`vcq.novel.summarize`, or ``{"status": "off",
#: "reason": ...}``), and ``novel_sites.tsv`` gains the evidence columns
#: ``het``, ``hom_alt``, ``hom_ref``, ``het_ab``, ``inbreeding_f``,
#: ``gnomad_within_10bp``, ``gnomad_within_200bp``, ``target_edge_distance``
#: and the ``class``; each estimate's ``label``; ``meta.singletons_per_mb``
#: (founder singletons per founder per Mb); ``fit.autosomal`` (the fit
#: without hemizygous); the controls estimate's details gain
#: ``n_missed_nearby`` and ``recall_setting_aside_nearby``; the titv
#: estimate's details gain ``reference`` and ``ti_fraction_expected``.
SCHEMA_VERSION = 17


@dataclass
class RunResult:
    """Everything vcq learned about one callset.

    Attributes
    ----------
    label
        Short name for the callset, shown in the report.
    estimates, skipped
        Every estimator's answer, and those that could not run with reasons.
    samples
        One dict per sample: counts, ratios, sex, and outlier flags.
    chromosomes
        Observed over expected variant counts per sample and chromosome.
    windows
        Variant density along the genome.
    meta
        Inputs, sizes, timings, and versions, for reproducibility.
    truth
        Known true rates, only for simulated data.
    pedigree_check
        Relatedness and the validation of the pedigree (``PedigreeCheck.to_dict()``)
        plus the trios excluded and sexes reset because of it; ``status`` is
        ``"skipped"`` with a ``reason`` when the check could not run.
        ``None`` only for results built outside :func:`vcq.run`.
    fit
        How well the estimators agree: heterogeneity per quantity and the
        agreement index (:func:`vcq.agreement.assess`). Added in schema 2.
    input
        Joint or merged, and the evidence behind the call
        (:class:`vcq.scan.input_type.InputDetection` as a dict).
    spectrum
        The samples the carrier spectrum is counted over: ``status``
        (``"pruned"`` or ``"not pruned"`` with a ``reason``), ``n_founders``,
        ``n_samples``, and the ``pruned`` samples with their close pairs.
        Added in schema 3.
    difficult
        The difficult-regions table (:func:`vcq.difficult_table.difficult_table`),
        or ``{"status": "off: <reason>"}`` when the split is off. Added in
        schema 16.
    novel
        gnomAD-absent sites by likely cause (:func:`vcq.novel.summarize`),
        or ``{"status": "off", "reason": ...}`` without a gnomAD bundle that
        holds variant positions.
    headline
        The run's answer in plain words (:func:`vcq.headline.build`), built
        from the rest of this result. Added in schema 17.
    """

    label: str
    estimates: list[Estimate]
    skipped: list[Skipped]
    samples: list[dict]
    chromosomes: dict
    windows: list[dict]
    meta: dict
    truth: dict | None = None
    pedigree_check: dict | None = None
    ancestry: dict = field(default_factory=dict)
    fit: dict = field(default_factory=dict)
    input: dict = field(default_factory=dict)
    spectrum: dict = field(default_factory=dict)
    difficult: dict | None = None
    novel: dict | None = None
    headline: dict | None = None
    _extra: dict = field(default_factory=dict, repr=False)

    # ------------------------------------------------------------ accessors
    @property
    def estimates_table(self) -> list[dict]:
        """Tidy rows: estimator, quantity, value, interval, n, note."""
        keys = ("estimator", "quantity", "value", "low", "high", "n", "demography", "missing_as", "note")
        return [{k: e.to_dict()[k] for k in keys} for e in self.estimates]

    def to_dict(self) -> dict:
        return {
            "schema_version": SCHEMA_VERSION,
            "label": self.label,
            "estimates": [e.to_dict() for e in self.estimates],
            "skipped": [s.to_dict() for s in self.skipped],
            "samples": self.samples,
            "chromosomes": self.chromosomes,
            "windows": self.windows,
            "meta": self.meta,
            "truth": self.truth,
            "pedigree_check": self.pedigree_check,
            "ancestry": self.ancestry,
            "fit": self.fit,
            "input": self.input,
            "spectrum": self.spectrum,
            "difficult": self.difficult,
            "novel": self.novel,
            "headline": self.headline,
        }

    # --------------------------------------------------------------- output
    def to_json(self, path: str) -> None:
        with open(path, "w") as out:
            json.dump(self.to_dict(), out)

    def to_html(self, path: str) -> None:
        from vcq.report import build_html

        with open(path, "w") as out:
            out.write(build_html([self.to_dict()]))

    def write(self, out_dir: str) -> None:
        """Write the report and every table to ``out_dir``."""
        os.makedirs(out_dir, exist_ok=True)
        self.to_html(os.path.join(out_dir, "vcq.html"))
        self.to_json(os.path.join(out_dir, "report.json"))
        _write_tsv(os.path.join(out_dir, "estimates.tsv"), self.estimates_table)
        _write_tsv(os.path.join(out_dir, "samples.tsv"), self.samples)
        with open(os.path.join(out_dir, "regions.bed"), "w") as out:
            for w in self.windows:
                # At gnomAD PASS variants when the bundle allows it (decision 0025).
                flag, ratio = (w["flag_pass"], w["ratio_pass"]) if "flag_pass" in w else (w["flag"], w["ratio"])
                if flag:
                    out.write(f"{w['chrom']}\t{w['start']}\t{w['end']}\t{flag}\t{ratio:.3f}\n")
        for e in self.estimates:
            if e.estimator == "controls":
                _write_tsv(os.path.join(out_dir, "controls.tsv"), e.details["table"])
        if self.difficult is not None and self.difficult.get("status") == "on":
            self._write_difficult(out_dir)
        if "novel_sites" in self._extra:
            write_novel_sites(os.path.join(out_dir, "novel_sites.tsv"), self._extra["novel_sites"])

    def _write_difficult(self, out_dir: str) -> None:
        """``difficult_regions.tsv``, ``difficult_intervals.tsv`` and ``difficult_samples.tsv``."""
        table = self.difficult
        _write_tsv(os.path.join(out_dir, "difficult_regions.tsv"), table["rows"])
        _write_tsv(
            os.path.join(out_dir, "difficult_intervals.tsv"),
            [{"key": key, **row} for key, rows in table["intervals"].items() for row in rows],
        )
        names = [row["sample"] for row in self.samples]
        _write_tsv(
            os.path.join(out_dir, "difficult_samples.tsv"),
            [
                {"sample": name, "key": key, "calls_per_mb": per["calls_per_mb"][i], "ratio": per["ratio"][i]}
                for key, per in table["samples"].items()
                for i, name in enumerate(names)
            ],
        )

    def summary(self) -> str:
        """A short plain-text summary for the terminal."""
        lines = [f"vcq  {self.label}"]
        assay = self.meta.get("assay")
        if assay == "exome":
            lines.append(f"  assay: exome, {self.meta['autosome_mb']:.1f} Mb of targets (autosomes), "
                         f"{self.meta['x_mb']:.1f} Mb (X)")
            n = self.meta.get("n_off_target", 0)
            lines.append(f"  {n} off-target record{'' if n == 1 else 's'} outside the targets, not counted")
        elif assay:
            lines.append(f"  assay: {assay}")
        if self.meta.get("mode", "full") != "full":
            pct = 100 * self.meta.get("sampled_fraction", 1.0)
            lines.append(f"  {self.meta['mode']} mode: {pct:.0f}% of the genome "
                         f"(seed {self.meta.get('seed', 0)}); rerun full before reporting")
        if self.input.get("input_type") == "merged":
            lines.append(f"  merged input ({self.input.get('source', 'auto')}): {self.input.get('reason', '')}")
            lines.append("  bounded estimators are shown for both readings of an unknown genotype")
        lines.extend(_set_aside_lines(self.meta))
        calls = self.meta.get("calls_per_mb")
        if calls:
            lines.append(f"  calls        {calls:.1f} non-reference genotype calls per sample per Mb")
        singletons = self.meta.get("singletons")
        if singletons and singletons.get("flagged"):
            lines.append(f"  RED FLAG     {singletons['reason']}")
        agree = self.fit.get("agreement") if self.fit else None
        if agree and agree["index"] is not None:
            flagged = f"; disagree on {', '.join(agree['flagged'])}" if agree["flagged"] else ""
            lines.append(f"  agreement    {agree['index']:5.1f}  (Q {agree['q']:.1f} on {agree['df']} df, "
                         f"p {agree['p']:.3g}{flagged})")
        heads = {Quantity.FP_PER_MB: "  false positives per sample per Mb",
                 Quantity.SENSITIVITY: "  sensitivity (fraction of real non-reference genotypes called)"}
        for quantity, head in heads.items():
            rows = [e for e in self.estimates if e.quantity is quantity]
            if rows:
                lines.append(head)
            for e in rows:
                reading = f"  [unknown as {e.missing_as}]" if e.missing_as else ""
                reading += "  [unreliable: no singletons]" if e.details.get("singletons_flagged") else ""
                lines.append(f"    {e.estimator:16s} {e.value:8.3f}  ({e.low:.3f} to {e.high:.3f}){reading}")
        if self.skipped:
            lines.append("  not run")
        for s in self.skipped:
            lines.append(f"    {s.estimator:16s} {s.reason}")
        check = self.pedigree_check
        if check and self.meta.get("pedigree"):
            if check["status"] == "ok":
                lines.append(f"  pedigree     {check['n_contradicted_pairs']} pairs contradict it, "
                             f"{len(check['excluded_trios'])} trios excluded, "
                             f"{check['n_sex_errors']} sex mismatches")
            else:
                lines.append(f"  pedigree     not checked: {check['reason']}")
        elif check:
            if check["status"] == "ok":
                kin, dups = relatedness_counts(check)
                lines.append(f"  relatedness  {kin} unexpected related pair{'' if kin == 1 else 's'}"
                             + (f", {dups} duplicate sample pair{'' if dups == 1 else 's'}" if dups else "")
                             + " (KING)")
            else:
                lines.append(f"  relatedness  not checked: {check['reason']}")
        if check and check.get("excess_het"):
            k = len(check["excess_het"])
            lines.append(f"               {k} sample{'' if k == 1 else 's'} with excess heterozygosity "
                         "(possible contamination) not judged for relatedness")
        anc = self.ancestry
        if anc:
            if anc.get("status") == "ok":
                counts = ", ".join(f"{k} {v}" for k, v in anc["counts"].items())
                lines.append(f"  ancestry     {counts} ({anc['n_sites']} reference sites)")
            else:
                lines.append(f"  ancestry     not estimated: {anc.get('reason', '')}")
        return "\n".join(lines)


def relatedness_counts(check: dict) -> tuple[int, int]:
    """``(related, duplicate)`` pairs among those contradicting the pedigree (or, without one, independence).

    ``check`` is ``pedigree_check`` with ``status`` ``"ok"``.
    """
    dups = sum("duplicate" in p["reason"] for p in check["pairs"] if p["contradicts"])
    return check["n_contradicted_pairs"] - dups, dups


def _set_aside_lines(meta: dict) -> list[str]:
    """What the difficult-region split set aside, in Mb and as a share of the territory.

    A run must say how much of its territory it left out of the main
    estimates (an assay must not quietly lose territory), per category and
    per named locus, or why the split is off. The top line is
    ``meta.territory``'s ``difficult_autosome_mb`` plus ``difficult_x_mb``
    (X in full, PAR included); the share is of the whole territory, main
    plus difficult on the autosomes and X. Each indented line is a region's
    ``territory_mb`` from ``meta.difficult.regions``: its bases in the run's
    territory on every analysed contig, non-PAR X included (a region's
    ``mb`` leaves non-PAR X out, as the difficult table does).
    """
    info = meta.get("difficult")
    if not info:
        return []
    if info.get("status") != "on":
        return [f"  set aside: none ({info.get('status', 'off')})"]
    sizes = meta.get("territory", {})
    regions = [r for r in info.get("regions", []) if r.get("territory_mb")]
    difficult_mb = sizes.get("difficult_autosome_mb", 0.0) + sizes.get("difficult_x_mb", 0.0)
    whole_mb = sizes.get("main_autosome_mb", 0.0) + sizes.get("main_x_mb", 0.0) + difficult_mb
    if whole_mb <= 0:
        return [f"  set aside: {difficult_mb:.3f} Mb in difficult regions"]

    def share(mb: float) -> str:
        return f"{100 * mb / whole_mb:.1f}%"

    # Categories in their documented order, named loci in the order the regions list them.
    order = {c: i for i, c in enumerate(CATEGORIES)}
    regions.sort(key=lambda r: order.get(r["category"], len(order)))
    # Three decimals, as `vcq regions` prints: an exome holds tens of kb of a named locus.
    lines = [f"  set aside: {difficult_mb:.3f} Mb in difficult regions ({share(difficult_mb)} of the territory)"]
    lines += [f"    {r['key']:18s} {r['territory_mb']:8.3f} Mb  {share(r['territory_mb']):>6s}" for r in regions]
    return lines


def _write_tsv(path: str, rows: list[dict]) -> None:
    if not rows:
        return
    with open(path, "w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def write_novel_sites(path: str, rows: list[dict]) -> None:
    """Write variants absent from the gnomAD bundle, one per line, with a header.

    Columns are :data:`vcq.novel.COLUMNS`: the site, ``carriers`` (samples
    with a non-reference genotype), ``slice`` (``main``, or ``difficult``
    for a variant inside a difficult region), the evidence
    :func:`vcq.novel.classify` judged it on and its ``class``. ``None`` is
    written as an empty cell. The header is written even when the list is
    empty, so an empty file means "none", not "not checked".
    """
    with open(path, "w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=list(NOVEL_COLUMNS), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
