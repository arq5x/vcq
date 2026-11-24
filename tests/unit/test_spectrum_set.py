"""Pruning close relatives from the carrier spectrum (docs/decisions/0012)."""

from __future__ import annotations

import numpy as np

from vcq.scan.sketch import spectrum_set

SAMPLES = ("a", "b", "c", "d", "e", "f")


def rel(a: str, b: str, kind: str) -> dict:
    return {"sample_a": a, "sample_b": b, "relationship": kind}


def run(pairs, missing=None, eligible=None):
    missing = np.zeros(len(SAMPLES), dtype=int) if missing is None else np.asarray(missing)
    eligible = np.ones(len(SAMPLES), dtype=bool) if eligible is None else np.asarray(eligible)
    mask, pruned = spectrum_set(SAMPLES, pairs, missing, eligible)
    return {s for s, k in zip(SAMPLES, mask) if k}, [p["sample"] for p in pruned]


def test_no_close_pairs_keeps_everyone():
    kept, pruned = run([rel("a", "b", "unrelated"), rel("c", "d", "not judged")])
    assert kept == set(SAMPLES) and pruned == []


def test_the_sample_in_most_pairs_goes_first():
    # A parent with two children: removing the parent breaks both pairs, but
    # the two children are siblings, so one of them goes too.
    pairs = [rel("a", "b", "parent-child"), rel("a", "c", "parent-child"), rel("b", "c", "siblings")]
    kept, pruned = run(pairs)
    assert len(pruned) == 2 and len(kept & {"a", "b", "c"}) == 1


def test_a_hub_is_removed_alone():
    pairs = [rel("a", x, "second-degree") for x in ("b", "c", "d")]
    kept, pruned = run(pairs)
    assert pruned == ["a"] and kept == {"b", "c", "d", "e", "f"}


def test_ties_go_to_more_missing_genotypes():
    kept, pruned = run([rel("a", "b", "duplicate")], missing=[5, 9, 0, 0, 0, 0])
    assert pruned == ["b"]
    kept, pruned = run([rel("a", "b", "duplicate")], missing=[9, 5, 0, 0, 0, 0])
    assert pruned == ["a"]


def test_full_ties_are_independent_of_pair_order():
    one = run([rel("a", "b", "siblings"), rel("c", "d", "siblings")])
    two = run([rel("d", "c", "siblings"), rel("b", "a", "siblings")])
    assert one == two


def test_only_eligible_samples_enter_and_none_is_spent_on_non_founders():
    # f is a child (not eligible) of a and b; a and b are unrelated founders.
    eligible = [True, True, True, True, True, False]
    kept, pruned = run([rel("a", "f", "parent-child"), rel("b", "f", "parent-child")], eligible=eligible)
    assert kept == {"a", "b", "c", "d", "e"} and pruned == []


def test_no_close_pair_remains_and_unknown_samples_are_ignored():
    pairs = [
        rel("a", "b", "duplicate"),
        rel("b", "c", "parent-child"),
        rel("c", "d", "siblings"),
        rel("d", "e", "second-degree"),
        rel("e", "a", "siblings"),
        rel("x", "a", "duplicate"),
    ]
    mask, pruned = spectrum_set(SAMPLES, pairs, np.zeros(6), np.ones(6, dtype=bool))
    kept = {s for s, k in zip(SAMPLES, mask) if k}
    for p in pairs:
        assert not ({p["sample_a"], p["sample_b"]} <= kept)
    assert all(row["pairs"] >= 1 and row["relationships"] for row in pruned)
