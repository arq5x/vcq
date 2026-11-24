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
#: ``meta.n_trios_listed``, ``fit``, ``input``, and ``missing_as`` on
#: estimates and ``input_type``/``views`` on the score.
SCHEMA_VERSION = 2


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
        peddy's validation of the pedigree (``PedigreeCheck.to_dict()``)
        plus the trios excluded and sexes reset because of it; ``status`` is
        ``"skipped"`` with a ``reason`` when the check could not run.
        ``None`` only for results built outside :func:`vcq.run`.
    fit
        How well the estimators agree: heterogeneity per quantity and the
        agreement index (:func:`vcq.scoring.fit.assess`). Added in schema 2.
    input
        Joint or merged, and the evidence behind the call
        (:class:`vcq.scan.input_type.InputDetection` as a dict).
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
    fit: dict = field(default_factory=dict)
    input: dict = field(default_factory=dict)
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
            "fit": self.fit,
            "input": self.input,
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

    def summary(self) -> str:
        """A short plain-text summary for the terminal."""
        lines = [f"vcq  {self.label}"]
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
        agree = self.fit.get("agreement") if self.fit else None
        if agree and agree["index"] is not None:
            flagged = f"; disagree on {', '.join(agree['flagged'])}" if agree["flagged"] else ""
            lines.append(f"  agreement    {agree['index']:5.1f}  (Q {agree['q']:.1f} on {agree['df']} df, "
                         f"p {agree['p']:.3g}{flagged})")
        for e in self.estimates:
            reading = f"  [unknown as {e.missing_as}]" if e.missing_as else ""
            lines.append(f"    {e.estimator:16s} {e.quantity.value:12s} {e.value:8.3f}  "
                         f"({e.low:.3f} to {e.high:.3f}){reading}")
        for s in self.skipped:
            lines.append(f"    {s.estimator:16s} skipped: {s.reason}")
        check = self.pedigree_check
        if check and self.meta.get("pedigree"):
            if check["status"] == "ok":
                lines.append(f"  pedigree     {check['n_contradicted_pairs']} pairs contradict it, "
                             f"{len(check['excluded_trios'])} trios excluded, "
                             f"{check['n_sex_errors']} sex mismatches (peddy)")
            else:
                lines.append(f"  pedigree     not checked: {check['reason']}")
        return "\n".join(lines)


@dataclass
class Comparison:
    """Several callsets of the same samples, side by side."""

    results: list[RunResult]

    def __getitem__(self, label: str) -> RunResult:
        return next(r for r in self.results if r.label == label)

    def difference(self, a: str, b: str) -> dict:
        """Score of ``a`` minus score of ``b``, with an approximate interval.

        The interval treats the two scores as independent, which is
        conservative for paired callsets.

        TODO(phase 6): replace with the paired bootstrap over samples and
        genomic blocks described in the design document.
        """
        ra, rb = self[a], self[b]
        if not (ra.score and rb.score):
            return {"a": a, "b": b, "difference": None}
        diff = ra.score.value - rb.score.value
        half = ((ra.score.high - ra.score.low) ** 2 + (rb.score.high - rb.score.low) ** 2) ** 0.5 / 2
        return {"a": a, "b": b, "difference": diff, "low": diff - half, "high": diff + half}

    def to_html(self, path: str) -> None:
        from vcq.report import build_html

        with open(path, "w") as out:
            out.write(build_html([r.to_dict() for r in self.results]))

    def write(self, out_dir: str) -> None:
        os.makedirs(out_dir, exist_ok=True)
        self.to_html(os.path.join(out_dir, "vcq.html"))
        for r in self.results:
            r.to_json(os.path.join(out_dir, f"{r.label}.report.json"))
        rows = [{"callset": r.label, **row} for r in self.results for row in r.estimates_table]
        _write_tsv(os.path.join(out_dir, "estimates.tsv"), rows)

    def summary(self) -> str:
        return "\n\n".join(r.summary() for r in self.results)


def _write_tsv(path: str, rows: list[dict]) -> None:
    if not rows:
        return
    with open(path, "w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
