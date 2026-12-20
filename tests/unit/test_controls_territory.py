from dataclasses import replace

import numpy as np

from vcq.config import SIMULATED, RunConfig
from vcq.estimators.base import Context, wilson
from vcq.estimators.controls import PositiveControls
from vcq.scan.counters import ControlSet, Counters
from vcq.scan.reader import HET
from vcq.scan.sketch import Pedigree
from vcq.scan.territory import Territory


def build(territory):
    ped = Pedigree(
        samples=("s0",), founders=np.array([True]), trios=np.zeros((0, 3), dtype=int),
        sex=np.zeros(1, dtype=np.int8),
    )
    c = Counters(n_samples=1, n_founders=1, n_trios=0, ab_bins=10)
    rows = [
        {"sample": "s0", "chrom": "chr1", "pos": p, "ref": "A", "alt": "C"}
        for p in (150, 160, 5000, 6000)
    ]
    c.control_obs[0] = (HET, 10, 10)
    c.control_obs[2] = (HET, 10, 10)
    controls = ControlSet(rows=rows, index={})
    config = RunConfig(genome=SIMULATED)
    return Context(c, ped, config, autosome_mb=10.0, x_mb=1.0, controls=controls,
                   territory=territory)


def test_controls_outside_exome_targets_are_reported_separately():
    t = Territory.from_regions([("chr1", 101, 200)], SIMULATED, assay="exome")
    est = PositiveControls().estimate(build(t))[0]
    assert [r["status"] for r in est.details["table"]] == [
        "detected", "site absent", "outside targets", "outside targets"]
    assert est.n == 2
    assert est.value == wilson(1, 2)[0]
    assert est.details["n_outside_targets"] == 2
    assert est.details["recall_including_outside"] == 0.25


def test_controls_without_territory_have_no_outside_status():
    est = PositiveControls().estimate(build(None))[0]
    assert "outside targets" not in est.details["status_counts"]
    assert est.n == 4
    assert est.details["n_outside_targets"] == 0


def test_every_control_outside_is_skipped():
    t = Territory.from_regions([("chr1", 1, 50)], SIMULATED, assay="exome")
    out = PositiveControls().estimate(build(t))
    assert out.reason == "every positive control falls outside the targets"


def test_controls_in_difficult_regions_get_their_own_recall():
    from vcq.scan.difficult import DifficultRegions, Region

    segdup = Territory.from_regions([("chr1", 101, 200)], SIMULATED)
    regions = DifficultRegions(SIMULATED, (Region("segdup", "segdup", "segdup", segdup),), ("test",))
    ctx = replace(build(None), difficult=regions)
    est = PositiveControls().estimate(ctx)[0]
    statuses = [r["status"] for r in est.details["table"]]
    assert statuses == ["difficult region", "difficult region", "detected", "site absent"]
    assert est.n == 2
    assert est.details["n_difficult"] == 2 and est.details["difficult_recall"] == 0.5


def test_every_control_in_a_difficult_region_skips_with_a_reason():
    from vcq.scan.difficult import DifficultRegions, Region

    segdup = Territory.from_regions([("chr1", 1, 10_000)], SIMULATED)
    regions = DifficultRegions(SIMULATED, (Region("segdup", "segdup", "segdup", segdup),), ("test",))
    out = PositiveControls().estimate(replace(build(None), difficult=regions))
    assert out.reason == "every positive control falls in a difficult region"


def test_exome_controls_on_target_in_a_difficult_region_are_not_outside_targets():
    from vcq.scan.difficult import DifficultRegions, Region

    targets = Territory.from_regions([("chr1", 101, 10_000)], SIMULATED, assay="exome")
    segdup = Territory.from_regions([("chr1", 101, 200)], SIMULATED)
    regions = DifficultRegions(SIMULATED, (Region("segdup", "segdup", "segdup", segdup),), ("test",))
    ctx = replace(
        build(targets.subtract(regions.union())),
        config=RunConfig(genome=SIMULATED, targets=targets, difficult=regions),
        difficult=regions,
    )
    est = PositiveControls().estimate(ctx)[0]
    statuses = [r["status"] for r in est.details["table"]]
    assert statuses == ["difficult region", "difficult region", "detected", "site absent"]
    assert est.details["n_outside_targets"] == 0
    assert est.details["n_difficult"] == 2 and est.details["difficult_recall"] == 0.5


def test_controls_on_contigs_the_run_did_not_scan_are_set_aside():
    # A --chroms run never reads other contigs: their controls are not misses.
    ctx = replace(build(None), chroms=("chr2",))
    rows = [*ctx.controls.rows, {"sample": "s0", "chrom": "chr2", "pos": 10, "ref": "A", "alt": "C"}]
    ctx.counters.control_obs[4] = (HET, 10, 10)
    ctx = replace(ctx, controls=ControlSet(rows=rows, index={}))
    est = PositiveControls().estimate(ctx)[0]
    statuses = [r["status"] for r in est.details["table"]]
    assert statuses == ["contig not scanned"] * 4 + ["detected"]
    assert est.n == 1 and est.value == 1.0
    assert est.details["n_not_scanned"] == 4


def test_controls_on_unanalysed_contigs_are_set_aside():
    from vcq.config import GRCH38

    ctx = replace(build(None), config=RunConfig(genome=GRCH38))
    rows = [*ctx.controls.rows, {"sample": "s0", "chrom": "chrY", "pos": 10, "ref": "A", "alt": "C"}]
    est = PositiveControls().estimate(replace(ctx, controls=ControlSet(rows=rows, index={})))[0]
    assert est.details["table"][-1]["status"] == "contig not scanned"
    assert est.n == 4


def test_every_control_on_an_unscanned_contig_is_skipped():
    out = PositiveControls().estimate(replace(build(None), chroms=("chr22",)))
    assert out.reason == "every positive control lies on a contig this run did not scan"
