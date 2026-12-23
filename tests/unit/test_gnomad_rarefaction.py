"""rarefaction runs unchanged on a gnomAD projection (docs/expectations/gnomad.md)."""

from __future__ import annotations

import numpy as np
import pytest

from vcq.config import BUILDS, SIMULATED, RunConfig
from vcq.estimators.base import Context, Quantity
from vcq.estimators.rarefaction import Rarefaction
from vcq.expectations.base import load_provider
from vcq.expectations.gnomad import GnomadProvider, build_provider
from vcq.scan.counters import Counters
from vcq.scan.sketch import Pedigree
from vcq.scan.territory import Territory

_T2 = Territory.from_regions([("chr1", 1, 2_000_000)], SIMULATED)

PEOPLE, N, MB = 5000, 60, 20.0


@pytest.fixture(scope="module")
def provider() -> GnomadProvider:
    rng = np.random.default_rng(2)
    sites = []
    for _ in range(6000):
        p = min(0.9, 10 ** rng.uniform(-4, 0))
        geno = rng.multinomial(PEOPLE, [(1 - p) ** 2, 2 * p * (1 - p), p * p])
        sites.append({"nfe": (int(geno[1] + 2 * geno[2]), 2 * PEOPLE, int(geno[2]))})
    return build_provider(sites, {"nfe": 1.0}, territory=_T2)


def context(provider, fp_per_mb: float, miss: float) -> Context:
    """Counters whose carrier histogram is the provider's expectation, plus singleton errors."""
    rng = np.random.default_rng(9)
    c = Counters(n_samples=N, n_founders=N, n_trios=0, ab_bins=20)
    windows = 20
    for w in range(windows):
        mean = provider.carrier_spectrum(N, miss) * MB / windows
        mean[1] += fp_per_mb * N * MB / windows
        c.carrier_hist[("chr1", w, "all")] = rng.poisson(mean)
    c.single[:] = 1
    ped = Pedigree.unrelated([f"S{i}" for i in range(N)])
    return Context(c, ped, RunConfig(genome=BUILDS["sim"]), MB, 0.0, provider)


def test_rarefaction_runs_on_a_gnomad_provider(provider):
    assert provider.max_n >= N
    out = Rarefaction().estimate(context(provider, fp_per_mb=0.0, miss=0.0))
    fp = next(e for e in out if e.quantity == Quantity.FP_PER_MB)
    sens = next(e for e in out if e.quantity == Quantity.SENSITIVITY)
    assert fp.value < 1.0 and sens.value > 0.97
    assert out[0].details["sfs"]


def test_rarefaction_on_a_gnomad_provider_sees_errors(provider):
    out = Rarefaction().estimate(context(provider, fp_per_mb=10.0, miss=0.1))
    fp = next(e for e in out if e.quantity == Quantity.FP_PER_MB)
    sens = next(e for e in out if e.quantity == Quantity.SENSITIVITY)
    assert 5.0 < fp.value < 15.0 and abs(sens.value - 0.9) < 0.05


def test_load_provider_picks_the_bundle_kind(provider, tmp_path):
    path = str(tmp_path / "g")
    provider.save(path)
    assert isinstance(load_provider(path), GnomadProvider)
    assert isinstance(load_provider(path + "/bundle.json"), GnomadProvider)
