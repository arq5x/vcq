"""Positive controls: variants known to be present in specific samples.

The one sensitivity estimator that needs no model. Each control is
classified as detected or by the way it was missed, which points to the
cause. See docs/estimators/controls.md.
"""

from __future__ import annotations

from vcq.estimators.base import (
    Context,
    Dependence,
    Estimate,
    Quantity,
    Skipped,
    register,
    wilson,
)
from vcq.scan.reader import HET, HOM_ALT, HOM_REF

_GENOTYPE = {"0/1": HET, "1/1": HOM_ALT}


def classify(
    row: dict,
    observed: tuple[int, int, int] | None,
    sample_present: bool,
    on_target: bool = True,
) -> str:
    """Label one control: ``detected`` or the reason it was missed.

    A control off the exome targets is never scanned, so its absence says
    nothing about the caller; it gets its own label before any observation
    is read.
    """
    if not sample_present:
        return "sample absent"
    if not on_target:
        return "outside targets"
    if observed is None:
        return "site absent"
    genotype = observed[0]
    if genotype == HOM_REF:
        return "called reference"
    if genotype < 0:
        return "no-call"
    expected = _GENOTYPE.get(row.get("genotype", ""))
    if expected is not None and expected != genotype:
        return "detected, genotype differs"
    return "detected"


@register
class PositiveControls:
    name = "controls"
    demography = Dependence.NONE

    def estimate(self, ctx: Context) -> list[Estimate] | Skipped:
        controls = ctx.controls
        if controls is None:
            return Skipped(self.name, "no positive-control file was supplied")
        samples = set(ctx.pedigree.samples)
        territory = ctx.territory
        exome = territory is not None and territory.assay == "exome"
        table = []
        for number, row in enumerate(controls.rows):
            observed = ctx.counters.control_obs.get(number)
            on_target = not exome or territory.contains(row["chrom"], row["pos"])
            status = classify(row, observed, row["sample"] in samples, on_target)
            table.append({
                "sample": row["sample"], "chrom": row["chrom"], "pos": row["pos"],
                "ref": row["ref"], "alt": row["alt"], "source": row.get("source", ""),
                "status": status,
                "ad_ref": observed[1] if observed else None,
                "ad_alt": observed[2] if observed else None,
            })
        present = [r for r in table if r["status"] != "sample absent"]
        if not present:
            return Skipped(self.name, "no control names a sample in this VCF")
        usable = [r for r in present if r["status"] != "outside targets"]
        n_outside = len(present) - len(usable)
        if not usable:
            return Skipped(self.name, "every positive control falls outside the targets")
        detected = sum(r["status"].startswith("detected") for r in usable)
        value, low, high = wilson(detected, len(usable))
        counts: dict[str, int] = {}
        for r in table:
            counts[r["status"]] = counts.get(r["status"], 0) + 1
        # Outside controls count as missed here, as an upper-bound view of
        # what the assay as a whole would recall.
        including = detected / len(present)
        return [
            Estimate(
                estimator=self.name,
                quantity=Quantity.SENSITIVITY,
                value=value, low=low, high=high, n=len(usable),
                demography=self.demography,
                note="Direct measurement, but controls are ascertained and may not "
                     "represent the whole genome.",
                details={
                    "table": table, "status_counts": counts,
                    "n_outside_targets": n_outside,
                    "recall_including_outside": including,
                },
            )
        ]
