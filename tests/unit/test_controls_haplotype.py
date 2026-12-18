"""Positive controls matched as haplotypes on the reference (decision 0024)."""

import numpy as np

from vcq.config import SIMULATED, RunConfig
from vcq.estimators.base import Context, wilson
from vcq.estimators.controls import PositiveControls
from vcq.scan.counters import ControlSet, Counters, window
from vcq.scan.reader import HET, HOM_REF
from vcq.scan.sketch import Pedigree

# Reference: 300 bases, "GGATGGCTCATACCCTCCAAT" at 201-221 (hg38 chr13:32357877-32357897).
SEQ = "C" * 200 + "GGATGGCTCATACCCTCCAAT" + "G" * 79
ROWS = [
    # 0: complex allele the callset split in two (CA>C at 209, A>T at 212).
    {"sample": "s0", "chrom": "chr1", "pos": 210, "ref": "ATA", "alt": "TT"},
    # 1: a different allele at the same place (C>A against C>T at 209).
    {"sample": "s0", "chrom": "chr1", "pos": 209, "ref": "C", "alt": "A"},
    # 2: REF disagrees with the reference.
    {"sample": "s0", "chrom": "chr1", "pos": 210, "ref": "GGG", "alt": "G"},
    # 3: exact match.
    {"sample": "s0", "chrom": "chr1", "pos": 209, "ref": "C", "alt": "T"},
    # 4: site called reference, nothing nearby.
    {"sample": "s0", "chrom": "chr1", "pos": 150, "ref": "C", "alt": "A"},
]


def context(with_reference=True):
    ped = Pedigree(samples=("s0",), founders=np.array([True]), trios=np.zeros((0, 3), dtype=int),
                   sex=np.zeros(1, dtype=np.int8))
    c = Counters(n_samples=1, n_founders=1, n_trios=0, ab_bins=10)
    c.control_obs[3] = (HET, 20, 10)
    c.control_obs[4] = (HOM_REF, 30, 0)
    split = [(209, "CA", "C", HET, 16, 20), (212, "A", "T", HET, 16, 20)]
    c.control_nearby[0] = split
    c.control_nearby[1] = [(209, "C", "T", HET, 20, 10)]
    c.control_nearby[3] = [(209, "C", "T", HET, 20, 10)]
    controls = ControlSet.from_rows(ROWS, ["s0"])
    if with_reference:
        for number, row in enumerate(ROWS):
            lo, hi = window(row)
            controls.sequence[number] = (lo, SEQ[lo - 1:hi])
    return Context(c, ped, RunConfig(genome=SIMULATED), autosome_mb=10.0, x_mb=1.0, controls=controls)


def table(ctx):
    est = PositiveControls().estimate(ctx)[0]
    return est, {i: r for i, r in enumerate(est.details["table"])}


def test_a_split_complex_allele_is_detected_with_its_calls():
    est, rows = table(context())
    assert rows[0]["status"] == "detected, different representation"
    assert rows[0]["matched_as"] == "209 CA>C; 212 A>T"
    assert (rows[0]["ad_ref"], rows[0]["ad_alt"]) == (16, 20)
    assert rows[3]["status"] == "detected" and rows[3]["matched_as"] is None


def test_a_different_allele_stays_missed_and_shows_what_is_nearby():
    _, rows = table(context())
    assert rows[1]["status"] == "site absent"
    assert rows[1]["nearby"] == "209 C>T 0/1 (20,10)"
    assert rows[4]["status"] == "called reference" and rows[4]["nearby"] is None


def test_a_control_whose_ref_disagrees_with_the_reference_is_set_aside():
    est, rows = table(context())
    assert rows[2]["status"] == "reference differs"
    assert est.details["n_reference_differs"] == 1
    # Recall counts 0, 1, 3, 4: two detected of four.
    assert est.n == 4 and est.value == wilson(2, 4)[0]
    assert est.details["haplotype_matching"] is True


def test_without_a_reference_alleles_match_exactly():
    est, rows = table(context(with_reference=False))
    assert [rows[i]["status"] for i in range(5)] == [
        "site absent", "site absent", "site absent", "detected", "called reference"]
    assert rows[0]["nearby"] == "209 CA>C 0/1 (16,20); 212 A>T 0/1 (16,20)"
    assert est.details["haplotype_matching"] is False and est.details["n_reference_differs"] == 0
