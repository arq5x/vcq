"""Positive controls: variants known to be present in specific samples.

The one sensitivity estimator that needs no model. Each control is
classified as detected or by the way it was missed, which points to the
cause. With a reference genome, a control missing at its own site is also
matched against its sample's nearby calls as a haplotype, so a variant
written another way still counts (docs/decisions/0024). See
docs/estimators/controls.md.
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
from vcq.haplotype import apply_edits, matching_calls
from vcq.scan.reader import HET, HOM_ALT, HOM_REF

_GENOTYPE = {"0/1": HET, "1/1": HOM_ALT}
_WRITTEN = {HET: "0/1", HOM_ALT: "1/1"}
#: A missed control with a call this close (bases) in its sample is "nearby".
NEARBY_BP = 5
#: Statuses that are not misses by the caller, so stay out of recall.
_SET_ASIDE = ("sample absent", "contig not scanned", "outside targets", "reference differs", "difficult region")


def classify(
    row: dict,
    observed: tuple[int, int, int] | None,
    sample_present: bool,
    on_target: bool = True,
    ref_agrees: bool = True,
    scanned: bool = True,
) -> str:
    """Label one control: ``detected`` or the reason it was missed.

    A control on a contig the run did not scan (``--chroms``, or one vcq
    never analyses) or off the exome targets is never scanned, so its absence says
    nothing about the caller; it gets its own label before any observation
    is read. So does a control whose REF disagrees with the reference
    genome: the control itself is wrong (coordinates or build).
    """
    if not sample_present:
        return "sample absent"
    if not scanned:
        return "contig not scanned"
    if not on_target:
        return "outside targets"
    if not ref_agrees:
        return "reference differs"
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
    label = "positive controls"
    demography = Dependence.NONE

    def estimate(self, ctx: Context) -> list[Estimate] | Skipped:
        controls = ctx.controls
        if controls is None:
            return Skipped(self.name, "no positive-control file was supplied")
        samples = set(ctx.pedigree.samples)
        territory = ctx.territory
        exome = territory is not None and territory.assay == "exome"
        difficult = ctx.difficult.union() if ctx.difficult is not None else None
        # With the split on, ``territory`` is the targets minus the difficult
        # regions; "outside targets" means outside the capture targets themselves.
        targets = ctx.config.targets if exome and ctx.config.targets is not None else territory
        in_difficult: list[bool] = []  # detected or not, per control set aside as difficult
        table = []
        n_missed_nearby = 0
        for number, row in enumerate(controls.rows):
            observed = ctx.counters.control_obs.get(number)
            nearby = sorted(ctx.counters.control_nearby.get(number, []))
            reference = controls.sequence.get(number)
            on_target = not exome or targets.contains(row["chrom"], row["pos"])
            control = (row["pos"], row["ref"], row["alt"])
            if reference is not None:
                start, bases = reference
            ref_agrees = reference is None or apply_edits(bases, start, [control]) is not None
            status = classify(row, observed, row["sample"] in samples, on_target, ref_agrees,
                              scanned=ctx.scanned(row["chrom"]))
            matched = None
            if status in ("site absent", "called reference", "no-call") and reference is not None:
                matched = matching_calls(bases, start, control, [call[:3] for call in nearby])
                if matched:
                    status = "detected, different representation"
                    first = next(call for call in nearby if call[:3] == matched[0])
                    observed = (first[3], first[4], first[5])
            # Checked by position, as targets are: the main recall covers the
            # main slice only, and difficult regions get their own.
            if status not in _SET_ASIDE and difficult is not None and difficult.contains(row["chrom"], row["pos"]):
                in_difficult.append(status.startswith("detected"))
                status = "difficult region"
            missed = not status.startswith("detected") and status not in _SET_ASIDE
            if missed and any(abs(call[0] - row["pos"]) <= NEARBY_BP for call in nearby):
                n_missed_nearby += 1
            table.append({
                "sample": row["sample"], "chrom": row["chrom"], "pos": row["pos"],
                "ref": row["ref"], "alt": row["alt"], "source": row.get("source", ""),
                "status": status,
                "ad_ref": observed[1] if observed else None,
                "ad_alt": observed[2] if observed else None,
                "matched_as": "; ".join(f"{p} {r}>{a}" for p, r, a in matched) if matched else None,
                # A miss lists what its sample does carry nearby: often the
                # same variant written differently, or a wrong control.
                "nearby": "; ".join(
                    f"{p} {r}>{a} {_WRITTEN[g]} ({ar},{aa})" for p, r, a, g, ar, aa in nearby
                ) if missed and nearby else None,
            })
        present = [r for r in table if r["status"] != "sample absent"]
        if not present:
            return Skipped(self.name, "no control names a sample in this VCF")
        n_outside = sum(r["status"] == "outside targets" for r in present)
        n_not_scanned = sum(r["status"] == "contig not scanned" for r in present)
        n_ref_differs = sum(r["status"] == "reference differs" for r in present)
        usable = [r for r in present if r["status"] not in _SET_ASIDE]
        n_difficult = len(in_difficult)
        if not usable and n_not_scanned == len(present):
            return Skipped(self.name, "every positive control lies on a contig this run did not scan")
        if not usable and n_outside and not n_difficult:
            return Skipped(self.name, "every positive control falls outside the targets")
        if not usable and n_difficult:
            where = "outside the targets or in a difficult region" if n_outside else "in a difficult region"
            return Skipped(self.name, f"every positive control falls {where}")
        if not usable:
            return Skipped(self.name, "every positive control's REF disagrees with the reference genome")
        detected = sum(r["status"].startswith("detected") for r in usable)
        value, low, high = wilson(detected, len(usable))
        counts: dict[str, int] = {}
        for r in table:
            counts[r["status"]] = counts.get(r["status"], 0) + 1
        # Outside controls count as missed here, as an upper-bound view of
        # what the assay as a whole would recall; wrong controls stay out.
        including = detected / (len(usable) + n_outside)
        # A miss with a call within a few bases is often the same variant
        # written differently, so recall is also read without those misses.
        kept = len(usable) - n_missed_nearby
        setting_aside = detected / kept if kept else None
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
                    "n_not_scanned": n_not_scanned,
                    "n_reference_differs": n_ref_differs,
                    "haplotype_matching": bool(controls.sequence),
                    "recall_including_outside": including,
                    "n_missed_nearby": n_missed_nearby,
                    "recall_setting_aside_nearby": setting_aside,
                    "n_difficult": n_difficult,
                    "difficult_recall": sum(in_difficult) / n_difficult if n_difficult else None,
                },
            )
        ]
