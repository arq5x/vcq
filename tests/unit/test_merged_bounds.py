"""Merged input: bounded estimates, one per reading of an unknown genotype."""

from __future__ import annotations

import numpy as np
import pytest

from vcq.config import SIMULATED, RunConfig
from vcq.estimators.base import Context, Dependence, Estimate, Quantity, Skipped
from vcq.estimators.transmission import Transmission
from vcq.scan.counters import Counters
from vcq.scan.sketch import Pedigree


def fp(name, value, demo=Dependence.NONE, missing_as=None):
    return Estimate(name, Quantity.FP_PER_MB, value, value * 0.9, value * 1.1, 100, demo, "n", missing_as=missing_as)


def sens(name, value, demo=Dependence.NONE, missing_as=None):
    return Estimate(
        name, Quantity.SENSITIVITY, value, value - 0.01, min(1.0, value + 0.01), 100, demo, "n", missing_as=missing_as
    )


UNAFFECTED = [
    fp("hemizygous", 10.0),
    fp("allele_fraction", 10.0),
    fp("titv", 10.0, Dependence.LOW),
    sens("controls", 0.95),
]
BOUNDED = [
    fp("transmission", 10.0, missing_as="ref"),
    sens("transmission", 0.90, missing_as="ref"),
    fp("transmission", 5.0, missing_as="unknown"),
    sens("transmission", 0.99, missing_as="unknown"),
]














# ------------------------------------------------------------- transmission
def context(input_type, unknown_informative):
    n_trios = 20
    ped = Pedigree(
        samples=tuple(f"s{i}" for i in range(3 * n_trios)),
        founders=np.array([False] * n_trios + [True] * 2 * n_trios),
        trios=np.array([[i, n_trios + 2 * i, n_trios + 2 * i + 1] for i in range(n_trios)]),
        sex=np.zeros(3 * n_trios, dtype=np.int8),
    )
    c = Counters(n_samples=3 * n_trios, n_founders=2 * n_trios, n_trios=n_trios, ab_bins=10)
    c.single[ped.founders] = 100
    c.common_inf[:], c.common_tx[:] = 50, 23  # t_common 0.46: sensitivity 0.92
    c.rare_inf[:], c.rare_tx[:] = 10, 4  # error fraction 1 - 0.4/0.46
    if unknown_informative:
        c.common_inf_u[:], c.common_tx_u[:] = 20, 10  # sensitivity 1.0 when unknown stays unknown
        c.rare_inf_u[:], c.rare_tx_u[:] = 10, 5  # error fraction 0
    config = RunConfig(genome=SIMULATED, input_type=input_type)
    return Context(c, ped, config, autosome_mb=10.0, x_mb=1.0, input_type=input_type)


def test_transmission_joint_input_is_unbounded():
    out = Transmission().estimate(context("joint", unknown_informative=True))
    assert len(out) == 2 and all(e.missing_as is None for e in out)


def test_transmission_merged_input_returns_both_readings():
    out = Transmission().estimate(context("merged", unknown_informative=True))
    by = {(e.quantity, e.missing_as): e for e in out}
    assert set(by) == {(q, m) for q in Quantity for m in ("ref", "unknown")}
    assert by[(Quantity.SENSITIVITY, "ref")].value == pytest.approx(0.92)
    assert by[(Quantity.SENSITIVITY, "unknown")].value == pytest.approx(1.0)
    assert by[(Quantity.FP_PER_MB, "unknown")].value < by[(Quantity.FP_PER_MB, "ref")].value


def test_transmission_merged_without_reference_parents_has_an_open_side():
    out = Transmission().estimate(context("merged", unknown_informative=False))
    assert {e.missing_as for e in out} == {"ref"}
    assert "unknown_view" in out[0].details


def test_transmission_skips_when_neither_reading_has_data():
    ctx = context("merged", unknown_informative=False)
    ctx.counters.common_inf[:] = 0
    assert isinstance(Transmission().estimate(ctx), Skipped)
