"""Misses with a call within 5 bp are counted and set aside in a second recall."""

import numpy as np
import pytest

from vcq.config import SIMULATED, RunConfig
from vcq.estimators.base import Context, wilson
from vcq.estimators.controls import PositiveControls
from vcq.scan.counters import ControlSet, Counters
from vcq.scan.reader import HET, HOM_REF
from vcq.scan.sketch import Pedigree


def estimate(n_detected=7, near=(1, 1), far=None, nothing=1):
    """Controls at position 1000 + 100 * i, detected first, then misses."""
    rows, obs, nearby = [], {}, {}
    for i in range(n_detected + len(near) + nothing + (1 if far else 0)):
        rows.append({"sample": "s0", "chrom": "chr1", "pos": 1000 + 100 * i, "ref": "A", "alt": "C"})
        obs[i] = (HET, 20, 10) if i < n_detected else (HOM_REF, 30, 0)
    n = n_detected
    for off in near:
        nearby[n] = [(rows[n]["pos"] + off, "A", "G", HET, 20, 10)]
        n += 1
    if far:
        nearby[n] = [(rows[n]["pos"] + far, "A", "G", HET, 20, 10)]
    ped = Pedigree(samples=("s0",), founders=np.array([True]), trios=np.zeros((0, 3), dtype=int),
                   sex=np.zeros(1, dtype=np.int8))
    c = Counters(n_samples=1, n_founders=1, n_trios=0, ab_bins=10)
    c.control_obs, c.control_nearby = obs, nearby
    ctx = Context(c, ped, RunConfig(genome=SIMULATED), autosome_mb=10.0, x_mb=1.0,
                  controls=ControlSet.from_rows(rows, ["s0"]))
    return PositiveControls().estimate(ctx)[0]


def test_nearby_misses_are_counted_and_set_aside_in_a_second_reading():
    est = estimate()
    assert est.n == 10
    assert est.details["n_missed_nearby"] == 2
    assert est.details["recall_setting_aside_nearby"] == pytest.approx(7 / 8)
    assert est.value == wilson(7, 10)[0]


def test_a_call_six_bases_away_is_not_nearby():
    est = estimate(near=(1,), far=6, nothing=1)
    assert est.details["n_missed_nearby"] == 1
    assert estimate(near=(-5,), nothing=2).details["n_missed_nearby"] == 1


def test_no_denominator_gives_none():
    est = estimate(n_detected=0, near=(1, 2), nothing=0)
    assert est.details["n_missed_nearby"] == 2
    assert est.details["recall_setting_aside_nearby"] is None
