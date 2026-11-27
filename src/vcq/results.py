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

from vcq.estimators.base import Estimate, Skipped
from vcq.scoring import Score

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
#: (``SingletonCheck.to_dict()``, docs/decisions/0018).
SCHEMA_VERSION = 7


@dataclass
class RunResult:
    """Everything vcq learned about one callset.

    Attributes
    ----------
    label
        Short name for the callset, used in comparisons.
    score
        The overall score, or ``None`` if it could not be computed.
    estimates, skipped
        Every estimator's answer, and those that could not run with reasons.
    pooled
        Pooled false positives per Mb and sensitivity.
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
        agreement index (:func:`vcq.scoring.fit.assess`). Added in schema 2.
    input
        Joint or merged, and the evidence behind the call
        (:class:`vcq.scan.input_type.InputDetection` as a dict).
    spectrum
        The samples the carrier spectrum is counted over: ``status``
        (``"pruned"`` or ``"not pruned"`` with a ``reason``), ``n_founders``,
        ``n_samples``, and the ``pruned`` samples with their close pairs.
        Added in schema 3.
    """

    label: str
    score: Score | None
    estimates: list[Estimate]
    skipped: list[Skipped]
    pooled: dict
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
            "score": self.score.to_dict() if self.score else None,
            "estimates": [e.to_dict() for e in self.estimates],
            "skipped": [s.to_dict() for s in self.skipped],
            "pooled": self.pooled,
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
                if w["flag"]:
                    out.write(f"{w['chrom']}\t{w['start']}\t{w['end']}\t{w['flag']}\t{w['ratio']:.3f}\n")
        for e in self.estimates:
            if e.estimator == "controls":
                _write_tsv(os.path.join(out_dir, "controls.tsv"), e.details["table"])
        if "novel_sites" in self._extra:
            write_novel_sites(os.path.join(out_dir, "novel_sites.tsv"), self._extra["novel_sites"])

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
        if self.score:
            s = self.score
            lines += [
                f"  score        {s.value:5.1f}  ({s.low:.1f} to {s.high:.1f})   grade {s.grade}",
                f"  precision    {s.precision[0]:.4f} ({s.precision[1]:.4f} to {s.precision[2]:.4f})",
                f"  sensitivity  {s.sensitivity[0]:.4f} ({s.sensitivity[1]:.4f} to {s.sensitivity[2]:.4f})",
            ]
        else:
            lines.append("  score        not available (see skipped estimators)")
        singletons = self.meta.get("singletons")
        if singletons and singletons.get("flagged"):
            lines.append(f"  RED FLAG     {singletons['reason']}")
        agree = self.fit.get("agreement") if self.fit else None
        if agree and agree["index"] is not None:
            flagged = f"; disagree on {', '.join(agree['flagged'])}" if agree["flagged"] else ""
            lines.append(f"  agreement    {agree['index']:5.1f}  (Q {agree['q']:.1f} on {agree['df']} df, "
                         f"p {agree['p']:.3g}{flagged})")
        for e in self.estimates:
            reading = f"  [unknown as {e.missing_as}]" if e.missing_as else ""
            reading += "  [not pooled]" if not e.pooled else ""
            lines.append(f"    {e.estimator:16s} {e.quantity.value:12s} {e.value:8.3f}  "
                         f"({e.low:.3f} to {e.high:.3f}){reading}")
        for s in self.skipped:
            lines.append(f"    {s.estimator:16s} skipped: {s.reason}")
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
                dups = sum("duplicate" in p["reason"] for p in check["pairs"] if p["contradicts"])
                kin = check["n_contradicted_pairs"] - dups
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


#: Version of ``comparison.json`` (written by :meth:`Comparison.write`).
COMPARISON_SCHEMA_VERSION = 1


@dataclass
class Comparison:
    """Several callsets of the same samples, side by side.

    Attributes
    ----------
    results
        One :class:`RunResult` per callset, in input order.
    replicates
        Bootstrap replicates for each pairwise difference.
    seed
        Seed for the bootstrap draws (the run's ``--seed``).
    units
        What the paired bootstrap resamples: ``"both"`` (samples and genomic
        blocks, the default), ``"blocks"``, or ``"samples"``; see
        :mod:`vcq.scoring.compare`.
    """

    results: list[RunResult]
    replicates: int = 200
    seed: int = 0
    units: str = "both"
    _differences: dict = field(default_factory=dict, repr=False)

    def __getitem__(self, label: str) -> RunResult:
        return next(r for r in self.results if r.label == label)

    def difference(self, a: str, b: str) -> dict:
        """Score of ``a`` minus score of ``b``, with a 95% interval.

        When both callsets hold the same samples and were assessed by
        :func:`vcq.compare`, the interval comes from a paired bootstrap over
        samples and genomic blocks (``method`` is ``"paired_bootstrap"``),
        and precision and sensitivity differences are reported too.
        Otherwise the two scores are treated as independent (``method`` is
        ``"unpaired"``, with the ``reason``), which is conservative for
        callsets of the same samples.

        Returns
        -------
        dict
            ``a``, ``b``, ``difference`` (score points; ``None`` when either
            score is missing), ``low``, ``high``, ``method``, and ``reason``.
            Paired results add ``precision`` and ``sensitivity`` (each a dict
            of ``difference``, ``low``, ``high``, as fractions),
            ``replicates``, ``failed``, ``seed``, ``units`` (what was
            resampled), and ``block_size``.
        """
        key = (a, b)
        if key not in self._differences:
            self._differences[key] = self._difference(a, b)
        return self._differences[key]

    def _difference(self, a: str, b: str) -> dict:
        from vcq.scoring.compare import MIN_SUCCESS_FRACTION, bootstrap, interval, pairing_problem

        ra, rb = self[a], self[b]
        if not (ra.score and rb.score):
            return {"a": a, "b": b, "difference": None, "method": None,
                    "reason": "a score is missing for at least one callset"}
        diff = ra.score.value - rb.score.value
        ia, ib = ra._extra.get("bootstrap"), rb._extra.get("bootstrap")
        reason = pairing_problem(ia, ib)
        if reason is None:
            boot = bootstrap(ia, ib, replicates=self.replicates, seed=self.seed, units=self.units)
            if len(boot.score) >= max(2, MIN_SUCCESS_FRACTION * self.replicates):
                low, high = interval(boot.score)
                out = {"a": a, "b": b, "difference": diff, "low": low, "high": high,
                       "method": "paired_bootstrap", "reason": None}
                for name, values in (("precision", boot.precision), ("sensitivity", boot.sensitivity)):
                    lo, hi = interval(values)
                    point = getattr(ra.score, name)[0] - getattr(rb.score, name)[0]
                    out[name] = {"difference": point, "low": lo, "high": hi}
                out.update(replicates=self.replicates, failed=boot.failed, seed=self.seed,
                           units=self.units, block_size=ia.block_size)
                return out
            reason = f"only {len(boot.score)} of {self.replicates} bootstrap replicates succeeded"
        half = ((ra.score.high - ra.score.low) ** 2 + (rb.score.high - rb.score.low) ** 2) ** 0.5 / 2
        return {"a": a, "b": b, "difference": diff, "low": diff - half, "high": diff + half,
                "method": "unpaired", "reason": reason}

    def differences(self) -> list[dict]:
        """:meth:`difference` for every pair, in input order (earlier minus later)."""
        labels = [r.label for r in self.results]
        return [self.difference(x, y) for i, x in enumerate(labels) for y in labels[i + 1:]]

    def to_dict(self) -> dict:
        """The pairwise differences, as written to ``comparison.json``."""
        return {
            "schema_version": COMPARISON_SCHEMA_VERSION,
            "callsets": [r.label for r in self.results],
            "replicates": self.replicates,
            "seed": self.seed,
            "differences": self.differences(),
        }

    def to_html(self, path: str) -> None:
        from vcq.report import build_html

        with open(path, "w") as out:
            out.write(build_html([r.to_dict() for r in self.results]))

    def write(self, out_dir: str) -> None:
        os.makedirs(out_dir, exist_ok=True)
        self.to_html(os.path.join(out_dir, "vcq.html"))
        for r in self.results:
            r.to_json(os.path.join(out_dir, f"{r.label}.report.json"))
            if "novel_sites" in r._extra:
                write_novel_sites(os.path.join(out_dir, f"{r.label}.novel_sites.tsv"), r._extra["novel_sites"])
        with open(os.path.join(out_dir, "comparison.json"), "w") as out:
            json.dump(self.to_dict(), out)
        rows = [{"callset": r.label, **row} for r in self.results for row in r.estimates_table]
        _write_tsv(os.path.join(out_dir, "estimates.tsv"), rows)

    def summary(self) -> str:
        parts = [r.summary() for r in self.results]
        lines = []
        for d in self.differences():
            if d["difference"] is None:
                lines.append(f"  {d['a']} - {d['b']}: not available ({d['reason']})")
                continue
            how = (f"paired bootstrap, {d['replicates']} replicates, seed {d['seed']}"
                   if d["method"] == "paired_bootstrap" else f"unpaired: {d['reason']}")
            lines.append(f"  {d['a']} - {d['b']}  {d['difference']:+.2f} "
                         f"({d['low']:+.2f} to {d['high']:+.2f})  [{how}]")
        if lines:
            parts.append("score differences\n" + "\n".join(lines))
        return "\n\n".join(parts)


def _write_tsv(path: str, rows: list[dict]) -> None:
    if not rows:
        return
    with open(path, "w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def write_novel_sites(path: str, sites: list[tuple[str, int, str, str, int]]) -> None:
    """Write variants absent from the gnomAD bundle, one per line, with a header.

    Columns: ``chrom``, ``pos``, ``ref``, ``alt``, ``carriers`` (samples with
    a non-reference genotype). The header is written even when the list is
    empty, so an empty file means "none", not "not checked".
    """
    with open(path, "w") as out:
        out.write("chrom\tpos\tref\talt\tcarriers\n")
        for chrom, pos, ref, alt, carriers in sites:
            out.write(f"{chrom}\t{pos}\t{ref}\t{alt}\t{carriers}\n")
