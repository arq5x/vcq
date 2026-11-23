"""Per-sample outlier flags are only trustworthy with enough samples.

On a seven-sample CEPH callset, robust-z flagged "outliers" that were just
small-cohort noise (and the rounded density column showed them as identical
to everyone else). Below a minimum cohort size no sample is flagged.
"""

from __future__ import annotations

from vcq.api import _sample_table
from vcq.scan.counters import Counters
from vcq.scan.sketch import Pedigree


def _counters(het: list[int]) -> Counters:
    n = len(het)
    c = Counters(n_samples=n, n_founders=n, n_trios=0, ab_bins=20)
    c.het[:] = het
    c.homalt[:] = 2
    c.ti[:] = 5
    c.tv[:] = 5
    return c


def _table(het: list[int]) -> list[dict]:
    ped = Pedigree.unrelated([f"s{i}" for i in range(len(het))])
    return _sample_table(_counters(het), ped, autosome_mb=10.0)


def test_small_cohort_flags_no_outliers():
    """Five samples, one wildly different, yet nothing is flagged."""
    rows = _table([8, 9, 10, 11, 500])
    assert all(row["outlier"] == "" for row in rows)


def test_clear_outlier_is_flagged_with_enough_samples():
    rows = _table([10] * 10 + [11] * 9 + [500])
    assert "nonref" in rows[-1]["outlier"]
    assert rows[0]["outlier"] == ""
