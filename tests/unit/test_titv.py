"""The titv estimator: its reference transition fraction (fast)."""

from __future__ import annotations

from dataclasses import replace

import numpy as np
import pytest

from vcq.config import BUILDS, SIMULATED, RunConfig
from vcq.estimators.base import Context, Skipped
from vcq.estimators.titv import ERROR_TI_FRACTION, TiTvMixture, error_fraction
from vcq.expectations.gnomad import build_provider
from vcq.scan.counters import ALL, COMMON, SINGLETON, Counters
from vcq.scan.sketch import Pedigree
from vcq.scan.territory import Territory

N, MB = 40, 2.0
_T = Territory.from_regions([("chr1", 1, 2_000_000)], SIMULATED)


@pytest.fixture(scope="module")
def v9():
    rng = np.random.default_rng(3)
    people, sites = 5000, []
    for i in range(6000):
        p = min(0.9, 10 ** rng.uniform(-4, 0))
        geno = rng.multinomial(people, [(1 - p) ** 2, 2 * p * (1 - p), p * p])
        # Rare variants are transitions less often than common ones, as in real exomes.
        alt = "G" if rng.random() < (0.6 if p < 0.01 else 0.7) else "C"
        sites.append(
            {
                "nfe": (int(geno[1] + 2 * geno[2]), 2 * people, int(geno[2])),
                "variant": ("chr1", 100 * (i + 1), "A", alt),
            }
        )
    return build_provider(sites, {"nfe": 1.0}, territory=_T)


def context(provider, ti_single=550, tv_single=450, ti_common=2100, tv_common=900) -> Context:
    c = Counters(n_samples=N, n_founders=N, n_trios=0, ab_bins=20)
    c.single[:] = 50
    # A spectrum with its singletons, so no estimate carries the missing-singletons caveat.
    exp = provider.carrier_spectrum(N) if provider is not None else 100.0 / np.arange(1, N + 2)
    c.carrier_hist[("chr1", 0, ALL)] = np.round(exp * MB).astype(np.int64)
    c.class_ti[SINGLETON], c.class_tv[SINGLETON] = ti_single, tv_single
    c.class_ti[COMMON], c.class_tv[COMMON] = ti_common, tv_common
    ped = Pedigree.unrelated([f"S{i}" for i in range(N)])
    return Context(c, ped, RunConfig(genome=BUILDS["sim"]), MB, 0.0, provider)


@pytest.fixture
def ctx_with_v9(v9):
    return context(v9)


@pytest.fixture
def ctx_with_v8(v9):
    return context(replace(v9, cells_ti_per_mb=None, cells_tv_per_mb=None))


def test_error_fraction_is_unclipped():
    assert error_fraction(0.6, 0.6) == 0.0
    assert error_fraction(ERROR_TI_FRACTION, 0.7) == pytest.approx(1.0)
    assert error_fraction(0.7, 0.6) < 0.0
    assert error_fraction(0.9 * 0.6 + 0.1 / 3, 0.6) == pytest.approx(0.1)


def test_calibrated_reference_is_used_with_a_v9_bundle(ctx_with_v9):
    e = TiTvMixture().estimate(ctx_with_v9)[0]
    assert e.details["reference"] == "gnomad"
    expected = ctx_with_v9.expectations.singleton_ti_fraction(ctx_with_v9.n_spectrum)
    assert e.details["ti_fraction_expected"] == pytest.approx(expected)
    assert e.details["error_fraction"] == pytest.approx(min(1.0, max(0.0, error_fraction(0.55, expected))))
    assert e.note == (
        "Compares singletons with gnomAD's expected transition fraction for singletons in a "
        "cohort of this size and ancestry; assumes errors are transitions one time in three."
    )
    # The cohort's common variants are still reported, but not used.
    assert e.details["ti_fraction_common"] == pytest.approx(0.7)


def test_calibration_lowers_the_estimate_when_rare_variants_have_lower_titv(ctx_with_v9, ctx_with_v8):
    calibrated = TiTvMixture().estimate(ctx_with_v9)[0]
    common = TiTvMixture().estimate(ctx_with_v8)[0]
    assert calibrated.details["ti_fraction_expected"] < common.details["ti_fraction_common"]
    assert calibrated.value < common.value


def test_falls_back_to_common_without_densities(ctx_with_v8):
    e = TiTvMixture().estimate(ctx_with_v8)[0]
    assert e.details["reference"] == "common"
    assert e.details["ti_fraction_expected"] is None
    assert e.details["error_fraction"] == pytest.approx(error_fraction(0.55, 0.7))
    assert e.note.startswith("Assumes real singletons share the transition fraction of common variants")


class NoTransitionDensities:
    """A provider without ``singleton_ti_fraction``, as an empirical bundle is."""

    def __init__(self, provider):
        self._provider = provider

    @property
    def max_n(self) -> int:
        return self._provider.max_n

    def carrier_spectrum(self, n, miss=0.0):
        return self._provider.carrier_spectrum(n, miss)


@pytest.mark.parametrize("provider", [None, "no densities"])
def test_falls_back_to_common_without_a_gnomad_bundle(v9, provider):
    exp = NoTransitionDensities(v9) if provider else None
    assert TiTvMixture().estimate(context(exp))[0].details["reference"] == "common"


def test_falls_back_to_common_below_two_people(v9):
    ctx = context(v9)
    ctx.counters.strata = {**ctx.counters.strata, ALL: 1}
    ctx.counters.carrier_hist[("chr1", 0, ALL)] = np.array([0, 100])
    assert ctx.n_spectrum == 1
    assert TiTvMixture().estimate(ctx)[0].details["reference"] == "common"


def test_calibrated_path_needs_no_common_variants(v9):
    e = TiTvMixture().estimate(context(v9, ti_common=0, tv_common=0))[0]
    assert e.details["reference"] == "gnomad"
    assert e.details["ti_fraction_common"] is None and e.details["titv_common"] is None
    assert isinstance(TiTvMixture().estimate(context(None, ti_common=0, tv_common=0)), Skipped)
