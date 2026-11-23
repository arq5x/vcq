"""Property tests: invariants that must hold for arbitrary inputs.

The central one: counters are additive, so splitting a stream of sites at
any point and merging the two halves gives the counters of the whole.
"""

from __future__ import annotations

import numpy as np
from hypothesis import given, settings
from hypothesis import strategies as st

from vcq.config import SIMULATED, RunConfig
from vcq.scan.counters import Accumulator, Counters
from vcq.scan.reader import Site
from vcq.scan.sketch import Pedigree

N = 9  # samples: 6 founders, then one child of (0, 1) and two of (2, 3)
PED = Pedigree(
    samples=tuple(f"s{i}" for i in range(N)),
    founders=np.array([True] * 6 + [False] * 3),
    trios=np.array([[6, 0, 1], [7, 2, 3], [8, 2, 3]]),
    sex=np.array([1, 2, 1, 2, 1, 2, 1, 2, 1], dtype=np.int8),
)
CONFIG = RunConfig(genome=SIMULATED, window=1000, ab_bins=10)


@st.composite
def sites(draw):
    chrom = draw(st.sampled_from(["chr1", "chr2", "chrX"]))
    gt = np.array(draw(st.lists(st.sampled_from([0, 0, 0, 1, 2, -1]), min_size=N, max_size=N)), dtype=np.int8)
    depth = np.array(draw(st.lists(st.integers(0, 40), min_size=N, max_size=N)), dtype=np.int32)
    alt = (depth * draw(st.floats(0, 1))).astype(np.int32)
    return Site(chrom, draw(st.integers(1, 5000)), "A", draw(st.sampled_from("CGT")), True,
                draw(st.booleans()), gt, depth - alt, alt)


def counters_of(stream) -> Counters:
    acc = Accumulator(PED, CONFIG)
    for site in stream:
        acc.add(site)
    return acc.counters


def assert_equal(a: Counters, b: Counters) -> None:
    for name in Counters._PER_SAMPLE + Counters._PER_SAMPLE_AB + Counters._PER_TRIO:
        assert np.array_equal(getattr(a, name), getattr(b, name)), name
    for name in ("chrom_nonref", "carrier_hist", "window_counts"):
        x, y = getattr(a, name), getattr(b, name)
        assert x.keys() == y.keys(), name
        assert all(np.array_equal(x[k], y[k]) for k in x), name
    assert a.class_ti == b.class_ti and a.class_tv == b.class_tv
    assert a.class_sites == b.class_sites
    assert a.n_sites == b.n_sites


@settings(max_examples=60, deadline=None)
@given(st.lists(sites(), min_size=0, max_size=40), st.integers(0, 40))
def test_merge_equals_single_pass(stream, cut):
    cut = min(cut, len(stream))
    merged = counters_of(stream[:cut]).merge(counters_of(stream[cut:]))
    assert_equal(merged, counters_of(stream))


@settings(max_examples=40, deadline=None)
@given(st.lists(sites(), min_size=1, max_size=30))
def test_merge_is_order_independent(stream):
    half = len(stream) // 2
    ab = counters_of(stream[:half]).merge(counters_of(stream[half:]))
    ba = counters_of(stream[half:]).merge(counters_of(stream[:half]))
    assert_equal(ab, ba)


@settings(max_examples=40, deadline=None)
@given(st.lists(sites(), min_size=1, max_size=30))
def test_counts_are_consistent(stream):
    c = counters_of(stream)
    autosomal = [s for s in stream if s.chrom != "chrX"]
    assert c.het.sum() == sum(int((s.gt == 1).sum()) for s in autosomal)
    assert c.total_carrier_hist().sum() == len(autosomal)
    assert (c.rare_tx <= c.rare_inf).all() and (c.common_tx <= c.common_inf).all()
    assert c.single[~PED.founders].sum() == 0  # singletons are counted in founders only
