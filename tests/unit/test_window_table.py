"""The per-window table divides exome windows by their target bases."""

from __future__ import annotations

from types import SimpleNamespace

import numpy as np

from vcq.api import _window_table
from vcq.config import BUILDS, RunConfig
from vcq.scan.territory import Territory

W = 100_000


def _counters(counts):
    return SimpleNamespace(window_counts={k: np.array([5, v]) for k, v in counts.items()})


def test_exome_windows_divide_by_target_bases():
    # Window 0 has 10,000 target bp, window 1 has 1,000, window 2 only 500.
    territory = Territory.from_regions(
        [("chr1", 1, 10_000), ("chr1", W + 1, W + 1_000), ("chr1", 2 * W + 1, 2 * W + 500)],
        BUILDS["sim"], assay="exome",
    )
    c = _counters({("chr1", 0): 100, ("chr1", 1): 10, ("chr1", 2): 5})
    rows = _window_table(c, RunConfig(genome=BUILDS["sim"], window=W), None, territory)
    assert [r["start"] for r in rows] == [0, W]  # the 500-bp window is left out
    assert [r["target_bp"] for r in rows] == [10_000, 1_000]
    assert [r["ratio"] for r in rows] == [1.0, 1.0]
    assert [r["flag"] for r in rows] == ["", ""]


def test_genome_windows_unchanged():
    territory = Territory.from_regions([("chr1", 1, 3 * W)], BUILDS["sim"])
    c = _counters({("chr1", 0): 100, ("chr1", 1): 10})
    rows = _window_table(c, RunConfig(genome=BUILDS["sim"], window=W), None, territory)
    assert "target_bp" not in rows[0]
    assert [r["nonref_genotypes"] for r in rows] == [100, 10]
