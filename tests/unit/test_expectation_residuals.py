"""Per-sample heterozygosity against its ancestry group's expectation."""

from __future__ import annotations

import numpy as np
import pytest

from vcq.api import jackknife_rate


def test_rate_is_the_genome_wide_rate():
    counts = {"1": np.array([100, 50]), "2": np.array([300, 150]), "3": np.array([200, 100])}
    rate, se = jackknife_rate(counts, {"1": 1.0, "2": 3.0, "3": 2.0})
    assert rate == pytest.approx([100.0, 50.0])
    assert se == pytest.approx([0.0, 0.0])  # every contig has the same rate


def test_jackknife_grows_with_contig_to_contig_spread():
    rng = np.random.default_rng(0)
    lengths = {str(i): 10.0 for i in range(20)}
    tight = {k: rng.poisson(1000, size=1) for k in lengths}
    loose = {k: np.array([int(v[0] * (1.5 if int(k) % 2 else 0.5))]) for k, v in tight.items()}
    _, se_tight = jackknife_rate(tight, lengths)
    _, se_loose = jackknife_rate(loose, lengths)
    assert se_loose[0] > 5 * se_tight[0]
    # Close to the Poisson standard error of the genome-wide rate.
    assert se_tight[0] == pytest.approx(np.sqrt(1000 * 20) / 200, rel=0.5)


def test_too_few_contigs_give_no_spread_and_unknown_lengths_are_ignored():
    rate, se = jackknife_rate({"1": np.array([10]), "2": np.array([20]), "Un": np.array([99])}, {"1": 1.0, "2": 1.0})
    assert rate == pytest.approx([15.0]) and np.isnan(se).all()
