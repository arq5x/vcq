"""Tests of differences between groups (vcq.stats.group_tests)."""

from __future__ import annotations

import numpy as np
import pytest
from scipy import stats

from vcq.stats.group_tests import bh, bootstrap, per_sample


def test_bh_matches_the_textbook_procedure_and_keeps_missing_values():
    p = [0.01, 0.04, None, 0.03, 0.2]
    q = bh(p)
    # Sorted p: 0.01, 0.03, 0.04, 0.2 -> raw 0.04, 0.06, 0.0533, 0.2 -> monotone 0.04, 0.0533, 0.0533, 0.2.
    assert q[2] is None
    assert q[0] == pytest.approx(0.04) and q[3] == pytest.approx(0.16 / 3) and q[1] == pytest.approx(0.16 / 3)
    assert q[4] == pytest.approx(0.2)
    assert bh([]) == [] and bh([None]) == [None]


def test_per_sample_finds_a_shifted_group_and_not_the_others():
    rng = np.random.default_rng(1)
    labels = np.array(["a"] * 40 + ["b"] * 40 + ["c"] * 40 + ["tiny"] * 2 + [""] * 5)
    values = rng.normal(0, 1, len(labels))
    values[labels == "c"] += 2.0
    values[:3] = np.nan
    t = per_sample(values, labels, ["a", "b", "c", "tiny"])
    assert t["test"] == "Kruskal-Wallis" and t["df"] == 2  # "tiny" has too few values
    assert t["p"] == pytest.approx(stats.kruskal(*(values[(labels == g) & np.isfinite(values)] for g in "abc")).pvalue)
    by = {r["group"]: r for r in t["groups"]}
    assert set(by) == {"a", "b", "c"} and by["a"]["n"] == 37
    assert by["c"]["p"] < 1e-6 and by["c"]["difference"] > 1.5
    # The rest of a grouping includes the shifted group, so the others read low against it, less strongly.
    assert by["a"]["difference"] < 0 and by["b"]["difference"] < 0
    assert by["c"]["p"] < min(by["a"]["p"], by["b"]["p"]) / 100
    assert per_sample(values, labels, ["a"]) is None
    assert per_sample(np.ones(len(labels)), labels, ["a", "b"])["p"] == 1.0


def test_bootstrap_compares_estimates_by_their_bootstrap_variance():
    rng = np.random.default_rng(2)
    fits = {
        "a": (0.10, rng.normal(0.10, 0.01, 200), 100),
        "b": (0.10, rng.normal(0.10, 0.01, 200), 100),
        "c": (0.20, rng.normal(0.20, 0.01, 200), 100),
    }
    rests = {
        "a": (0.15, rng.normal(0.15, 0.007, 200), 200),
        "b": (0.15, rng.normal(0.15, 0.007, 200), 200),
        "c": (0.10, rng.normal(0.10, 0.007, 200), 200),
    }
    t = bootstrap(fits, rests)
    assert t["test"] == "Wald (bootstrap)" and t["df"] == 2 and t["p"] < 1e-6
    by = {r["group"]: r for r in t["groups"]}
    assert by["c"]["p"] < 1e-6 and by["c"]["difference"] == pytest.approx(0.10)
    same = bootstrap({"a": fits["a"], "b": fits["b"]}, {"a": fits["b"], "b": fits["a"]})
    assert same["p"] > 0.5 and all(r["p"] > 0.5 for r in same["groups"])
    assert bootstrap({"a": fits["a"]}, rests) is None
    # A pinned estimate (no variance) does not divide by zero.
    flat = bootstrap({"a": (0.0, np.zeros(200), 10), "b": (0.0, np.zeros(200), 10)}, {})
    assert flat["p"] == pytest.approx(1.0)
