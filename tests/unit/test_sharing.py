"""Rare-variant sharing between relatives: pairs, families, and the rate algebra."""

from __future__ import annotations

import numpy as np
import pytest

from vcq.estimators.sharing import clusters, rates
from vcq.scan.sketch import IBD, RELATEDNESS, families, relative_pairs

SAMPLES = ("dad", "mom", "kid1", "kid2", "x", "x_dup", "y")
TRIOS = np.array([[2, 0, 1], [3, 0, 1]])


def judged(a, b, kind):
    return {"sample_a": a, "sample_b": b, "relationship": kind}


def test_pairs_come_from_relatedness_and_the_pedigree():
    pairs = relative_pairs(
        SAMPLES,
        [judged("x", "x_dup", "duplicate"), judged("kid1", "dad", "parent-child"), judged("x", "y", "unrelated")],
        TRIOS,
    )
    named = {(p["sample_a"], p["sample_b"]): (p["relationship"], p["source"]) for p in pairs}
    assert named == {
        ("dad", "kid1"): ("parent-child", "relatedness"),
        ("dad", "kid2"): ("parent-child", "pedigree"),
        ("mom", "kid1"): ("parent-child", "pedigree"),
        ("mom", "kid2"): ("parent-child", "pedigree"),
        ("kid1", "kid2"): ("siblings", "pedigree"),
        ("x", "x_dup"): ("duplicate", "relatedness"),
    }
    assert all(p["r"] == RELATEDNESS[p["relationship"]] for p in pairs)


def test_a_judged_relationship_wins_over_the_pedigree():
    [pair] = [
        p
        for p in relative_pairs(SAMPLES, [judged("kid1", "kid2", "parent-child")], TRIOS)
        if {p["sample_a"], p["sample_b"]} == {"kid1", "kid2"}
    ]
    assert pair["relationship"] == "parent-child" and pair["source"] == "relatedness"


def test_a_family_holds_every_relative_of_either_member():
    pairs = [(0, 2, "parent-child"), (1, 2, "parent-child"), (2, 3, "siblings"), (4, 5, "duplicate")]
    fam = families(7, pairs)
    assert set(np.flatnonzero(fam[0])) == {0, 1, 2, 3}  # dad-kid1: mom and kid2 too
    assert set(np.flatnonzero(fam[3])) == {4, 5}


def test_relatedness_is_the_ibd_sharing_of_one_allele():
    for kind, (k0, k1, k2) in IBD.items():
        assert k0 + k1 + k2 == pytest.approx(1.0)
        assert RELATEDNESS[kind] == pytest.approx(k1 / 2 + k2)
    assert RELATEDNESS == {"duplicate": 1.0, "parent-child": 0.5, "siblings": 0.5, "second-degree": 0.25}


@pytest.mark.parametrize("miss, phi", [(0.0, 0.0), (0.1, 0.2), (0.3, 0.05)])
def test_rates_invert_the_expected_counts(miss, phi):
    kinds = ("parent-child", "siblings", "second-degree", "duplicate")
    r = np.array([RELATEDNESS[k] for k in kinds])
    k0 = np.array([IBD[k][0] for k in kinds])
    k1 = np.array([IBD[k][1] for k in kinds])
    outside = np.full((4, 2), 100)
    private_inf = np.full((4, 2, 1), 1000.0)
    rare_inf = np.full((4, 2, 1), 2000.0)
    # Every rare site has 3 outside alleles: p = 3 / 200.
    alt, alt_sq = rare_inf * 3, rare_inf * 9
    p = 3 / 200
    background = (k0 * (2 * p - p * p) + k1 * p / 2)[:, None, None] * rare_inf
    private_shared = private_inf * (1 - phi) * (1 - miss) * r[:, None, None]
    rare_shared = rare_inf * (1 - miss) * r[:, None, None] + background
    sens, got_phi, _ = rates(private_inf, private_shared, rare_inf, rare_shared, alt, alt_sq, r, k0, k1, outside)
    assert sens == pytest.approx(1 - miss) and got_phi == pytest.approx(phi)


def test_rates_are_nan_without_rare_calls():
    z = np.zeros((1, 2, 1))
    one = np.array([0.5])
    sens, phi, _ = rates(z, z, z, z, z, z, one, np.zeros(1), np.ones(1), np.array([[10, 10]]))
    assert np.isnan(sens) and np.isnan(phi)


def test_families_are_resampled_whole():
    pairs = [{"a": 0, "b": 2}, {"a": 1, "b": 2}, {"a": 2, "b": 3}, {"a": 4, "b": 5}]
    assert sorted(sorted(g.tolist()) for g in clusters(pairs)) == [[0, 1, 2], [3]]
