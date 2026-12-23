"""Transmission's rate at a fixed cohort size, and by the parent's reads (decision 0038, D and E)."""

from __future__ import annotations

from dataclasses import replace

import numpy as np
import pytest

from vcq.config import BUILDS, RunConfig
from vcq.estimators.transmission import at_fixed_size, by_fraction, singleton_weights
from vcq.scan import counters
from vcq.scan.counters import Accumulator, carrier_bins
from vcq.scan.reader import Site
from vcq.scan.sketch import Pedigree


def test_weights_are_the_chance_of_being_alone_in_the_subset():
    w = singleton_weights(total=10, size=4, bins=8)
    assert w[0] == pytest.approx(1.0)  # one carrier: alone in any subset
    # Two carriers: the other is missed by all 3 further draws from 9.
    assert w[1] == pytest.approx(6 / 9)
    assert w[7] == 0.0  # 7 others among 9: 3 draws cannot miss them
    assert singleton_weights(total=4, size=4, bins=3) == pytest.approx([1, 0, 0])


def test_the_kept_carrier_counts_hold_nearly_all_the_weight():
    for total in (500, 2573, 50_000):
        bins = carrier_bins(total)
        w = singleton_weights(total, 500, bins)
        assert w[-1] < 1e-4 or bins == total
    assert carrier_bins(499) == 0


def test_a_subset_is_predicted_from_the_whole_cohort():
    """Weighting the full cohort gives the singletons and false share a real subset has."""
    rng = np.random.default_rng(1)
    total, size, sites = 400, 100, 40_000
    k = np.minimum(rng.geometric(0.15, sites), 60)
    alone = rng.hypergeometric(k, total - k, size) == 1  # carriers drawn into the subset
    false = rng.random(sites) < 0.1 / k
    hist = np.bincount(k, minlength=total + 1)
    tx = np.zeros((1, 60, 3, 2))
    # Every carrier is a parent; a real call is sent half the time.
    tx[0, :, 0, 0] = np.bincount(k, weights=k, minlength=61)[1:]
    tx[0, :, 0, 1] = np.bincount(k, weights=k * 0.5 * ~false, minlength=61)[1:]
    common = np.array([[[1e6, 5e5], [0, 0], [0, 0]]])
    got = at_fixed_size(tx, common, hist, mb=10.0, size=size)
    assert got["singletons_per_mb"] == pytest.approx(alone.sum() / size / 10.0, rel=0.03)
    assert got["error_fraction"] == pytest.approx(false[alone].mean(), abs=0.01)
    assert got["fp_per_mb"] == pytest.approx(got["error_fraction"] * got["singletons_per_mb"])


def test_the_scan_counts_carriers_and_fractions(monkeypatch):
    monkeypatch.setattr(counters, "FIXED_SIZE", 3)
    # child, father, mother, and three unrelated people.
    ped = replace(Pedigree.unrelated([f"s{i}" for i in range(6)]), trios=np.array([[0, 1, 2]]),
                  founders=np.array([False, True, True, True, True, True]))
    acc = Accumulator(ped, RunConfig(genome=BUILDS["sim"]), None)

    def add(gt, pos, father_alt):
        gt = np.array(gt, dtype=np.int8)
        alt = np.where(gt == 1, 10, 0)
        alt[1] = father_alt
        acc.add(Site("chr1", pos, "A", "C", True, False, gt, 20 - alt, alt))

    add([1, 1, 0, 0, 0, 0], 100, 5)  # the father's singleton, sent, a quarter of his reads
    add([0, 1, 0, 1, 0, 0], 200, 10)  # two carriers, not sent
    c = acc.counters
    assert c.tx_carriers[0, 0, 0].tolist() == [1, 1] and c.tx_carriers[0, 1, 0].tolist() == [1, 0]
    rows = by_fraction(c.tx_fraction)
    assert [(r["low"], r["singleton_informative"], r["t_singleton"]) for r in rows if r["singleton_informative"]] == [
        (0.2, 1, 1.0)
    ]
