"""The spectrum estimator on synthetic counters (fast); recovery on simulated calls is in tests/statistical."""

from __future__ import annotations

import numpy as np
import pytest
from scipy.stats import hypergeom

from vcq.config import BUILDS, SIMULATED, RunConfig
from vcq.estimators.base import Context, Quantity, Skipped
from vcq.estimators.spectrum import SpectrumFit, project
from vcq.expectations.empirical import EmpiricalProvider
from vcq.expectations.gnomad import build_provider
from vcq.scan.counters import Counters
from vcq.scan.sketch import Pedigree
from vcq.scan.territory import Territory

_T2 = Territory.from_regions([("chr1", 1, 2_000_000)], SIMULATED)

MB, WINDOWS = 30.0, 30


def gnomad_sites(rng, groups=("afr", "nfe"), people=5000, n=6000):
    sites = []
    for _ in range(n):
        site = {}
        for g in groups:
            p = min(0.9, 10 ** rng.uniform(-4, 0))
            geno = rng.multinomial(people, [(1 - p) ** 2, 2 * p * (1 - p), p * p])
            site[g] = (int(geno[1] + 2 * geno[2]), 2 * people, int(geno[2]))
        sites.append(site)
    return sites


@pytest.fixture(scope="module")
def provider():
    return build_provider(gnomad_sites(np.random.default_rng(3)), {"afr": 0.5, "nfe": 0.5}, territory=_T2)


def context(provider, n, fp, miss, strata=None):
    """Counters whose carrier histograms are Poisson draws from the provider plus singleton errors."""
    rng = np.random.default_rng(1)
    sizes = {"all": n, **(strata or {})}
    c = Counters(n_samples=n, n_founders=n, n_trios=0, ab_bins=20, strata=strata)
    for name, size in sizes.items():
        one = provider if name == "all" else provider.with_weights({"AFR": {"afr": 1}, "EUR": {"nfe": 1}}[name])
        for w in range(WINDOWS):
            mean = one.carrier_spectrum(size, miss) * MB / WINDOWS
            mean[1] += fp * size * MB / WINDOWS
            c.carrier_hist[("chr1", w, name)] = rng.poisson(mean)
    ped = Pedigree.unrelated([f"S{i}" for i in range(n)])
    return Context(c, ped, RunConfig(genome=BUILDS["sim"]), MB, 0.0, provider)


def by_quantity(out):
    return {e.quantity: e for e in out}


@pytest.mark.parametrize("fp, miss", [(0.0, 0.0), (5.0, 0.05), (20.0, 0.15)])
def test_recovers_injected_rates(provider, fp, miss):
    est = by_quantity(SpectrumFit().estimate(context(provider, 60, fp, miss)))
    assert est[Quantity.FP_PER_MB].value == pytest.approx(fp, abs=0.6)
    assert est[Quantity.SENSITIVITY].value == pytest.approx(1 - miss, abs=0.02)
    assert est[Quantity.FP_PER_MB].low <= est[Quantity.FP_PER_MB].value <= est[Quantity.FP_PER_MB].high


def test_shape_and_scale_flag_errors(provider):
    clean = SpectrumFit().estimate(context(provider, 60, 0.0, 0.0))[0].details
    noisy = SpectrumFit().estimate(context(provider, 60, 20.0, 0.0))[0].details
    assert clean["shape_kl_bits"] < 1e-3 and clean["scale_ratio"] == pytest.approx(1.0, abs=0.03)
    assert noisy["shape_kl_bits"] > 10 * clean["shape_kl_bits"] and noisy["scale_ratio"] > 1.1


def test_curve_is_a_density_over_log_bins_that_keeps_each_series_total(provider):
    details = SpectrumFit().estimate(context(provider, 60, 5.0, 0.05))[0].details
    v = details["curve"]
    widths = np.array(v["last"]) - np.array(v["first"]) + 1
    assert v["first"][0] == 1 and v["last"][-1] == details["n"]
    pairs = (("expected", "expected_per_mb"), ("fitted", "fitted_per_mb"), ("observed", "observed_per_mb"))
    for series, binned in pairs:
        y = np.array([0.0 if x is None else x for x in v[series]])
        assert (y * widths).sum() == pytest.approx(sum(details[binned]), rel=2e-3), series
    assert len(v["carriers"]) == len(v["neutral"]) == len(widths)


def test_fits_each_ancestry_label_against_its_group(provider):
    ctx = context(provider, 60, 5.0, 0.05, strata={"AFR": 30, "EUR": 30})
    rows = {r["label"]: r for r in SpectrumFit().estimate(ctx)[0].details["by_label"]}
    assert rows["AFR"]["group"] == "afr" and rows["EUR"]["group"] == "nfe"
    for row in rows.values():
        assert row["fp_per_mb"] == pytest.approx(5.0, abs=1.0)
        assert row["sensitivity"] == pytest.approx(0.95, abs=0.04)


def test_skips_without_a_bundle_or_people(provider):
    ctx = context(provider, 60, 0.0, 0.0)
    assert isinstance(SpectrumFit().estimate(Context(ctx.counters, ctx.pedigree, ctx.config, MB, 0.0)), Skipped)
    assert isinstance(SpectrumFit().estimate(context(provider, 8, 0.0, 0.0)), Skipped)


def test_projection_is_hypergeometric_and_keeps_sites():
    hist = np.array([0, 5, 3, 2, 0, 1])
    out = project(hist, 3)
    assert out.sum() == pytest.approx(hist.sum())
    # Mean carriers scale by m / n.
    assert (np.arange(4) * out).sum() == pytest.approx((np.arange(6) * hist).sum() * 3 / 5)
    assert out[1] == pytest.approx(sum(h * hypergeom.pmf(1, 5, c, 3) for c, h in enumerate(hist)))


def test_empirical_provider_thins_like_the_binomial():
    hist = np.zeros(41)
    hist[1:] = 100.0 / np.arange(1, 41)
    exp = EmpiricalProvider(hist, 1.0, {})
    thinned = exp.carrier_spectrum(20, miss=0.1)
    assert thinned.sum() == pytest.approx(exp.carrier_spectrum(20).sum())
    mean = (np.arange(21) * thinned).sum()
    assert mean == pytest.approx(0.9 * (np.arange(21) * exp.carrier_spectrum(20)).sum())


def test_curve_carries_site_counts_and_their_total(provider):
    details = SpectrumFit().estimate(context(provider, 60, 5.0, 0.05))[0].details
    v = details["curve"]
    widths = np.array(v["last"]) - np.array(v["first"]) + 1
    assert len(v["sites"]) == len(widths) and all(isinstance(s, int) for s in v["sites"])
    assert v["total_sites"] == sum(v["sites"])
    # Site counts are the plotted density times the bin width and the territory.
    density = np.array([0.0 if x is None else x for x in v["observed"]])
    assert np.allclose(v["sites"], density * widths * MB, rtol=2e-3, atol=1)
    assert v["total_sites"] == pytest.approx(sum(details["observed_per_mb"]) * MB, rel=2e-3)
