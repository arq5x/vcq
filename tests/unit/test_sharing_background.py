"""Sharing subtracts chance sharing with the partner's own ancestry group (decision 0038)."""

from __future__ import annotations

from dataclasses import replace

import numpy as np

from vcq.config import BUILDS, RunConfig
from vcq.estimators.sharing import rates
from vcq.scan.counters import Accumulator
from vcq.scan.sketch import IBD, Pedigree, families, sharing_background

CONFIG = RunConfig(genome=BUILDS["sim"])


def test_background_uses_the_partners_group_when_it_is_large_enough():
    pairs = ((0, 1, "siblings"), (2, 3, "siblings"))
    # 0 and 1 in a group with 12 others; 2 in a group of its own; 3 unlabelled.
    labels = np.array(["AFR", "AFR", "EAS", "UNKNOWN"] + ["AFR"] * 12 + ["EUR"] * 4)
    reference, n = sharing_background(families(len(labels), pairs), pairs, labels)
    assert reference.tolist() == [["AFR", "AFR"], [None, None]]
    assert n.tolist() == [[12, 12], [18, 18]]  # else everyone outside the family


def test_background_without_labels_is_the_whole_cohort():
    pairs = ((0, 1, "siblings"),)
    reference, n = sharing_background(families(30, pairs), pairs, None)
    assert reference.tolist() == [[None, None]] and n.tolist() == [[28, 28]]


def two_populations(own_group: bool, miss: float = 0.03, seed: int = 0) -> tuple[float, float]:
    """Sharing's rates in 60 trios from two populations with very different allele frequencies."""
    rng = np.random.default_rng(seed)
    trios, n = 60, 60 * 3 + 240
    child, father, mother = np.arange(trios), np.arange(trios, 2 * trios), np.arange(2 * trios, 3 * trios)
    pop = np.concatenate([np.tile(np.arange(trios) % 2, 3), np.arange(240) % 2])
    labels = np.array(["AFR", "EUR"])[pop]
    pairs = tuple((int(c), int(p), "parent-child") for c in child for p in (father[c], mother[c]))
    ped = replace(Pedigree.unrelated([f"s{i}" for i in range(n)]), relatives=pairs,
                  labels=labels if own_group else None)
    acc = Accumulator(ped, CONFIG, None)
    for _ in range(6000):
        high = rng.uniform(0.0, 0.25)
        p = np.where(pop == rng.integers(2), high, high / 20)
        hap = rng.random((n, 2)) < p[:, None]
        pick = rng.integers(0, 2, (trios, 2))
        hap[child, 0], hap[child, 1] = hap[father, pick[:, 0]], hap[mother, pick[:, 1]]
        g = hap.sum(axis=1).astype(np.int8)
        g[(g == 1) & (rng.random(n) < miss)] = 0
        acc._sharing(acc.counters, g, 0)
    c = acc.counters
    k0, k1, _ = IBD["parent-child"]
    ones = np.ones(len(pairs))
    return rates(c.private_inf, c.private_shared, c.rare_shared_inf, c.rare_shared, c.rare_alt, c.rare_alt_sq,
                 0.5 * ones, k0 * ones, k1 * ones, acc.background_n)[:2]


def test_own_group_frequencies_recover_recall_in_a_mixed_cohort():
    sensitivity, _ = two_populations(own_group=True)
    assert abs(sensitivity - 0.97) < 0.015, sensitivity


def test_whole_cohort_frequencies_overstate_recall_in_a_mixed_cohort():
    """The bias decision 0038 removes, so the test above can fail."""
    sensitivity, _ = two_populations(own_group=False)
    assert sensitivity > 1.0, sensitivity


def test_recall_uses_variants_carried_by_5_to_20_percent():
    n = 102  # 100 people outside the one pair
    ped = replace(Pedigree.unrelated([f"s{i}" for i in range(n)]), relatives=((0, 1, "siblings"),))
    acc = Accumulator(ped, CONFIG, None)
    for carriers, counted in ((1, 0), (4, 0), (5, 1), (20, 1), (21, 0)):
        before = int(acc.counters.rare_shared_inf.sum())
        g = np.zeros(n, dtype=np.int8)
        g[0] = 1
        g[2 : 2 + carriers] = 1
        acc._sharing(acc.counters, g, 0)
        assert int(acc.counters.rare_shared_inf.sum()) - before == counted, carriers
