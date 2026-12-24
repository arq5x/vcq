"""gnomAD's expected number of sites follows the chromosomes scanned (docs/decisions/0040)."""

from __future__ import annotations

from dataclasses import replace

import numpy as np
import pytest

from vcq.api import _fit
from vcq.config import BUILDS, SIMULATED, RunConfig
from vcq.estimators.base import Context, Quantity
from vcq.estimators.rarefaction import Rarefaction
from vcq.estimators.spectrum import SpectrumFit
from vcq.expectations.gnomad import CONTIG_SD, build_provider
from vcq.headline import PARTIAL_GENOME, UNINFORMATIVE, precision, tags
from vcq.scan.counters import Counters
from vcq.scan.sketch import Pedigree
from vcq.scan.territory import Territory

PEOPLE, N, MB = 5000, 60, 20.0


@pytest.fixture(scope="module")
def bundle():
    """chr1 and chr2, 1 Mb each: chr2 has half of chr1's sites; group b also differs between them."""
    rng = np.random.default_rng(2)
    sites = []
    for chrom, count in (("chr1", 6000), ("chr2", 3000)):
        for i in range(count):
            site = {"variant": (chrom, 10 + 100 * i, "A", "G")}
            for g, shift in (("a", 1.0), ("b", 0.5 if chrom == "chr2" else 1.0)):
                p = min(0.9, shift * 10 ** rng.uniform(-4, 0))
                geno = rng.multinomial(PEOPLE, [(1 - p) ** 2, 2 * p * (1 - p), p * p])
                site[g] = (int(geno[1] + 2 * geno[2]), 2 * PEOPLE, int(geno[2]))
            sites.append(site)
    territory = Territory.from_regions([("chr1", 1, 1_000_000), ("chr2", 1, 1_000_000)], SIMULATED)
    return build_provider(sites, {"a": 1.0, "b": 0.0}, territory=territory)


def context(provider, truth: np.ndarray, fp_per_mb: float = 0.0) -> Context:
    rng = np.random.default_rng(9)
    c = Counters(n_samples=N, n_founders=N, n_trios=0, ab_bins=20)
    for w in range(20):
        mean = truth * MB / 20
        mean[1] += fp_per_mb * N * MB / 20
        c.carrier_hist[("chr2", w, "all")] = rng.poisson(mean)
    c.single[:] = 1
    ped = Pedigree.unrelated([f"S{i}" for i in range(N)])
    return Context(c, ped, RunConfig(genome=BUILDS["sim"]), MB, 0.0, provider)


def by_quantity(estimator, ctx):
    out = estimator.estimate(ctx)
    return {e.quantity: e for e in out}


def test_the_whole_genome_is_left_exactly_alone(bundle):
    whole = bundle.with_scanned({"1": 0.7, "2": 1.0})
    assert whole.territory_scale == 1.0 and whole.territory_scale_sd == 0.0 and not whole.partial_genome
    assert np.array_equal(whole.carrier_spectrum(N), bundle.carrier_spectrum(N))
    assert bundle.territory_scale == 1.0 and not bundle.partial_genome


def test_one_contig_scales_every_total_to_its_own_density(bundle):
    one = bundle.with_scanned({"2": 1.0})
    f = bundle.nonref_per_mb_by_contig()["2"] / bundle.nonref_per_mb()
    assert 0.5 < f < 0.85 and one.partial_genome
    assert one.territory_scale == pytest.approx(f)
    assert one.nonref_per_mb() == pytest.approx(bundle.nonref_per_mb_by_contig()["2"])
    assert one.carrier_spectrum(N) == pytest.approx(f * bundle.carrier_spectrum(N))
    assert one.sites_per_mb(np.array([5, N])) == pytest.approx(f * bundle.sites_per_mb(np.array([5, N])))
    # Half the genome, one contig: the full spread less the part shared with the genome.
    assert one.territory_scale_sd == pytest.approx(CONTIG_SD * np.sqrt(0.5))


def test_the_scale_follows_the_ancestry_weights(bundle):
    one = bundle.with_scanned({"2": 1.0})
    b = one.with_weights({"b": 1.0})
    assert b.territory_scale == pytest.approx(
        bundle.nonref_per_mb_by_contig("b")["2"] / bundle.with_weights({"b": 1.0}).nonref_per_mb())
    assert b.territory_scale < one.territory_scale


def test_contigs_the_bundle_lacks_are_ignored_and_no_sums_means_no_scale(bundle):
    assert bundle.with_scanned({"2": 1.0, "7": 5.0}).territory_scale == bundle.with_scanned({"2": 1.0}).territory_scale
    assert not bundle.with_scanned({"7": 5.0}).partial_genome
    old = replace(bundle, sums={k: v for k, v in bundle.sums.items() if k != "by_contig"})
    assert old.with_scanned({"2": 1.0}).territory_scale == 1.0


def test_a_saved_bundle_does_not_keep_the_run_s_scale(bundle, tmp_path):
    from vcq.expectations.gnomad import GnomadProvider

    bundle.with_scanned({"2": 1.0}).save(str(tmp_path / "b"))
    assert not GnomadProvider.load(str(tmp_path / "b")).partial_genome


def test_spectrum_on_one_contig_recovers_recall_and_sees_false_calls(bundle):
    one = bundle.with_scanned({"2": 1.0})
    ctx = context(one, one.carrier_spectrum(N), fp_per_mb=2.0)
    fixed = by_quantity(SpectrumFit(), ctx)
    old = by_quantity(SpectrumFit(), replace(ctx, expectations=bundle))
    # The fault: the density gap hides false calls, and reads as missed ones.
    assert old[Quantity.FP_PER_MB].value < 0.5
    assert old[Quantity.SENSITIVITY].value < fixed[Quantity.SENSITIVITY].value
    assert fixed[Quantity.SENSITIVITY].value > 0.95
    assert fixed[Quantity.FP_PER_MB].value == pytest.approx(2.0, abs=1.0)
    assert fixed[Quantity.FP_PER_MB].details["partial_genome"]["scale"] == pytest.approx(one.territory_scale, abs=1e-3)
    assert "part of the genome" in fixed[Quantity.FP_PER_MB].note
    assert old[Quantity.FP_PER_MB].details["partial_genome"] is None


@pytest.mark.parametrize("estimator", [SpectrumFit(), Rarefaction()])
def test_the_interval_holds_the_scale_s_own_error(bundle, estimator, monkeypatch):
    one = bundle.with_scanned({"2": 1.0})
    ctx = context(one, one.carrier_spectrum(N, 0.1), fp_per_mb=40.0)
    wide = by_quantity(estimator, ctx)[Quantity.FP_PER_MB]
    monkeypatch.setattr("vcq.expectations.gnomad.CONTIG_SD", 0.0)
    narrow = by_quantity(estimator, ctx)[Quantity.FP_PER_MB]
    assert wide.value == narrow.value
    assert wide.high - wide.low > narrow.high - narrow.low


def test_rarefaction_false_calls_of_a_partial_genome_stay_out_of_the_headline(bundle):
    one = bundle.with_scanned({"2": 1.0})
    ctx = context(one, one.carrier_spectrum(N), fp_per_mb=40.0)
    estimates = [*SpectrumFit().estimate(ctx), *Rarefaction().estimate(ctx)]
    fit = _fit(estimates)
    meta = {"autosome_mb": MB, "assay": "genome"}
    rows = {r["estimator"]: r for r in precision([e.to_dict() for e in estimates], meta, fit)["rows"]}
    assert PARTIAL_GENOME in rows["rarefaction"]["tags"] and PARTIAL_GENOME not in rows["spectrum"]["tags"]
    ranged = precision([e.to_dict() for e in estimates], meta, fit)["range"]
    assert UNINFORMATIVE not in rows["spectrum"]["tags"] and ranged == rows["spectrum"]["per_sample"]
    judged = (fit["autosomal"].get("heterogeneity") or {}).get("fp_per_mb") or {"influence": []}
    assert "rarefaction" not in [i["estimator"] for i in judged["influence"]]
    recall = next(e for e in estimates if e.estimator == "rarefaction" and e.quantity == Quantity.SENSITIVITY)
    assert PARTIAL_GENOME not in tags(recall.to_dict(), meta, fit)
