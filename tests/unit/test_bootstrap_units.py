"""Unit tests for the comparison bootstrap's pure pieces."""

from __future__ import annotations

import numpy as np
import pytest

from vcq.api import bootstrap_block_size
from vcq.config import BUILDS
from vcq.estimators.base import Dependence, Estimate, Quantity
from vcq.scan.counters import ControlSet
from vcq.scan.plan import block_mb, scanned_mb
from vcq.scan.sketch import Pedigree
from vcq.scoring import pool
from vcq.scoring.compare import (
    _resampled_controls,
    _resampled_pedigree,
    draw_samples,
    interval,
    pool_weights,
)


def _estimate(value: float, low: float, high: float) -> Estimate:
    return Estimate("x", Quantity.FP_PER_MB, value, low, high, 10, Dependence.NONE, "")


@pytest.mark.parametrize("seed", range(5))
def test_pool_weights_reproduce_pool(seed):
    """Fixed-weight pooling at the full data equals the reported pooled value."""
    rng = np.random.default_rng(seed)
    k = int(rng.integers(1, 6))
    values = rng.uniform(1, 20, k)
    halves = rng.uniform(0.01, 5, k)
    estimates = [_estimate(v, v - h, v + h) for v, h in zip(values, halves)]
    w = pool_weights(estimates)
    assert (w * values).sum() / w.sum() == pytest.approx(pool(estimates).value)


def test_block_mb_sums_to_scanned_mb_with_par():
    genome = BUILDS["GRCh38"]
    regions = [("chr1", 1, 2_500_000), ("chrX", 1, 3_000_000), ("chrX", 155_000_001, 156_040_895), ("chrM", 1, 16_569)]
    blocks = block_mb(regions, genome, 1_000_000)
    auto, x = scanned_mb(regions, genome)
    assert sum(v[0] for v in blocks.values()) == pytest.approx(auto)
    assert sum(v[1] for v in blocks.values()) == pytest.approx(x)
    assert blocks[("chr1", 2)] == pytest.approx((0.5, 0.0))
    assert ("chrM", 0) not in blocks  # excluded contigs have no length


def test_block_size_is_whole_windows_and_about_the_target():
    assert bootstrap_block_size(3_100_000_000, 1_000_000) == 31_000_000
    assert bootstrap_block_size(3_200_000, 200_000) == 200_000  # never below one window
    size = bootstrap_block_size(8_000_000, 250_000, target=10)
    assert size % 250_000 == 0 and 8_000_000 / size <= 10


def test_draw_samples_keeps_the_founder_count():
    founders = np.array([True] * 6 + [False] * 4)
    rng = np.random.default_rng(0)
    for _ in range(20):
        idx = draw_samples(founders, rng)
        assert len(idx) == 10
        assert founders[idx].sum() == 6


def test_trios_follow_their_child():
    ped = Pedigree(
        samples=("dad", "mom", "kid1", "kid2"),
        founders=np.array([True, True, False, False]),
        trios=np.array([[2, 0, 1], [3, 0, 1]]),
        sex=np.array([1, 2, 1, 2], dtype=np.int8),
    )
    new, trio_idx = _resampled_pedigree(ped, np.array([0, 0, 3, 3]))
    assert new.samples == ("dad", "dad", "kid2", "kid2")
    assert trio_idx.tolist() == [1, 1]
    assert new.trios.tolist() == [[2, 0, -1], [3, 0, -1]]  # mom was not drawn
    assert new.founders.tolist() == [True, True, False, False]


def test_controls_follow_samples_and_blocks():
    rows = [
        {"sample": "s0", "chrom": "chr1", "pos": 10, "ref": "A", "alt": "G"},
        {"sample": "s1", "chrom": "chr1", "pos": 1_500, "ref": "A", "alt": "G"},
        {"sample": "gone", "chrom": "chr1", "pos": 10, "ref": "A", "alt": "G"},
    ]
    ped = Pedigree.unrelated(["s0", "s1"])
    observed = {0: (1, 5, 5)}
    controls, obs = _resampled_controls(
        ControlSet(rows, {}), observed, ped, np.array([0, 0]), {("chr1", 0): 3, ("chr1", 1): 1}, 1000
    )
    # s0 drawn twice, its block three times: six copies, all observed; s1 not drawn.
    assert len(controls.rows) == 6
    assert all(r["sample"] == "s0" for r in controls.rows)
    assert sorted(obs) == list(range(6))


def test_interval_is_percentile():
    low, high = interval(np.arange(1001, dtype=float))
    assert low == pytest.approx(25.0) and high == pytest.approx(975.0)
