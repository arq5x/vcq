"""The missing-singletons flag (docs/decisions/0018)."""

from __future__ import annotations

import numpy as np
import pytest

from vcq.config import BUILDS, SIMULATED, RunConfig
from vcq.estimators.base import Context, Skipped
from vcq.estimators.rarefaction import Rarefaction
from vcq.estimators.spectrum import SpectrumFit
from vcq.estimators.titv import TiTvMixture
from vcq.expectations.gnomad import build_provider
from vcq.scan.counters import COMMON, SINGLETON, Counters
from vcq.scan.sketch import Pedigree
from vcq.scan.territory import Territory
from vcq.singletons import CAVEAT, check_singletons

MB = 20.0


def neutral_hist(n: int, theta: float = 1000.0) -> np.ndarray:
    """Expected carrier histogram under a constant population size: about theta / k."""
    hist = np.zeros(n + 1, dtype=np.int64)
    hist[1:] = np.round(theta / np.arange(1, n + 1))
    return hist


def test_neutral_spectrum_is_not_flagged():
    check = check_singletons(neutral_hist(100), MB)
    assert not check.flagged
    assert check.s1 == 1000 and check.s2 == 500 and check.ratio == pytest.approx(2.0)
    assert check.n_people == 100


def test_too_few_singletons_is_flagged():
    hist = neutral_hist(100)
    hist[1] = 60  # s1 / s2 = 0.12, as in the GLnexus min_AQ1 cohort
    check = check_singletons(hist, MB)
    assert check.flagged and "singleton" in check.reason


def test_ratio_is_not_judged_below_fifty_people():
    hist = neutral_hist(30)
    hist[1] = 0
    check = check_singletons(hist, MB)
    assert not check.flagged and check.ratio == 0.0


def test_no_variants_is_not_flagged():
    check = check_singletons(np.zeros(101, dtype=np.int64), MB)
    assert not check.flagged and check.ratio is None


def test_far_below_expected_singletons_is_flagged_even_with_a_plausible_ratio():
    hist = neutral_hist(100)  # ratio 2, but only 50 singletons per Mb
    expected = 4 * hist[1] / MB * 1.01  # observed / expected just under 0.25
    check = check_singletons(hist, MB, expected_s1_per_mb=expected)
    assert check.flagged
    assert check.observed_over_expected == pytest.approx(0.25 / 1.01)
    assert not check_singletons(hist, MB, expected_s1_per_mb=hist[1] / MB).flagged


def test_to_dict_has_the_json_fields():
    d = check_singletons(neutral_hist(100), MB, expected_s1_per_mb=50.0).to_dict()
    assert set(d) >= {"s1", "s2", "ratio", "n_people", "expected_s1_per_mb", "flagged"}


# ----------------------------------------------------------- the estimators

_T = Territory.from_regions([("chr1", 1, 2_000_000)], SIMULATED)
N = 60


@pytest.fixture(scope="module")
def provider():
    rng = np.random.default_rng(2)
    people, sites = 5000, []
    for _ in range(6000):
        p = min(0.9, 10 ** rng.uniform(-4, 0))
        geno = rng.multinomial(people, [(1 - p) ** 2, 2 * p * (1 - p), p * p])
        sites.append({"nfe": (int(geno[1] + 2 * geno[2]), 2 * people, int(geno[2]))})
    return build_provider(sites, {"nfe": 1.0}, territory=_T)


def context(provider, drop_singletons: bool) -> Context:
    rng = np.random.default_rng(9)
    c = Counters(n_samples=N, n_founders=N, n_trios=0, ab_bins=20)
    for w in range(20):
        hist = rng.poisson(provider.carrier_spectrum(N) * MB / 20)
        if drop_singletons:
            hist[1] = 0
        c.carrier_hist[("chr1", w, "all")] = hist
    c.single[:] = 0 if drop_singletons else 50
    # titv's founder-singleton class keeps enough SNVs to run either way.
    c.class_ti[SINGLETON], c.class_tv[SINGLETON] = 600, 300
    c.class_ti[COMMON], c.class_tv[COMMON] = 2000, 1000
    ped = Pedigree.unrelated([f"S{i}" for i in range(N)])
    return Context(c, ped, RunConfig(genome=BUILDS["sim"]), MB, 0.0, provider)


def test_context_compares_with_the_bundle(provider):
    check = context(provider, drop_singletons=False).singletons
    assert check.expected_s1_per_mb == pytest.approx(provider.carrier_spectrum(N)[1])
    assert check.observed_over_expected == pytest.approx(1.0, abs=0.1)
    assert not check.flagged


@pytest.mark.parametrize("estimator", [Rarefaction(), SpectrumFit(), TiTvMixture()])
def test_singleton_estimators_run_but_are_not_pooled_when_flagged(provider, estimator):
    """Decision 0019: every check runs; fits on a callset without singletons stay out of the score."""
    out = estimator.estimate(context(provider, drop_singletons=True))
    assert not isinstance(out, Skipped) and out
    for e in out:
        assert e.pooled is False
        assert e.note.startswith(CAVEAT)
        assert e.details["singletons_flagged"] is True


@pytest.mark.parametrize("estimator", [Rarefaction(), SpectrumFit(), TiTvMixture()])
def test_singleton_estimators_carry_no_caveat_when_not_flagged(provider, estimator):
    out = estimator.estimate(context(provider, drop_singletons=False))
    assert not isinstance(out, Skipped)
    for e in out:
        assert not e.note.startswith(CAVEAT) and "singletons_flagged" not in e.details
    if estimator.name != "spectrum":  # spectrum is never pooled (decision 0013)
        assert all(e.pooled for e in out)
