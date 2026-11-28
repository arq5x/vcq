"""The missing-singletons flag on simulated calls with and without a MAC >= 2 filter (decision 0018).

Marked ``slow``: it simulates a mid-sized cohort and runs vcq twice.
"""

from __future__ import annotations

import pytest

import vcq
from vcq.config import BUILDS, RunConfig
from vcq.expectations.empirical import build_bundle
from vcq.simulate import simulate

pytestmark = pytest.mark.slow

SINGLETON_ESTIMATORS = {"rarefaction", "spectrum", "titv"}


def drop_singletons(src: str, dst: str) -> None:
    """Write ``src`` without its sites of minor allele count one, as a ``MAC >= 2`` filter would."""
    import pysam

    with pysam.VariantFile(src) as vin, pysam.VariantFile(dst, "wz", header=vin.header) as vout:
        for rec in vin:
            if sum(a or 0 for s in rec.samples.values() for a in s["GT"]) >= 2:
                vout.write(rec)
    pysam.tabix_index(dst, preset="vcf", force=True)


@pytest.fixture(scope="module")
def runs(tmp_path_factory):
    out = tmp_path_factory.mktemp("singletons")
    manifest = simulate(
        str(out),
        n_unrelated=60,
        n_families=15,
        n_panel=200,
        n_autosomes=3,
        chrom_length=2_000_000,
        seed=11,
        modes={"balanced": {"fp_per_mb": 8.0, "fn": 0.05}},
        anomalies=False,
    )
    bundle = str(out / "bundle.json")
    build_bundle(manifest["panel"], RunConfig(genome=BUILDS["sim"])).save(bundle)
    vcf = manifest["modes"]["balanced"]["vcf"]
    filtered = str(out / "mac2.vcf.gz")
    drop_singletons(vcf, filtered)
    kwargs = dict(build="sim", pedigree=manifest["ped"], bundle=bundle, window=250_000)
    return {"unfiltered": vcq.run(vcf, **kwargs), "mac2": vcq.run(filtered, **kwargs)}


def test_unfiltered_calls_are_not_flagged(runs):
    r = runs["unfiltered"]
    assert not r.meta["singletons"]["flagged"]
    assert r.meta["singletons"]["ratio"] > 2
    assert SINGLETON_ESTIMATORS <= {e.estimator for e in r.estimates}


def test_mac_filter_is_flagged_and_singleton_estimators_carry_a_caveat(runs):
    r = runs["mac2"]
    check = r.meta["singletons"]
    # Founder singletons shared with a child survive the filter, so the ratio
    # does not reach zero; it still falls below one.
    assert check["flagged"] and check["ratio"] < 1
    # Decision 0019: they still run, reported with a caveat.
    ran = [e for e in r.estimates if e.estimator in SINGLETON_ESTIMATORS]
    assert {e.estimator for e in ran} == SINGLETON_ESTIMATORS
    assert all(e.details.get("singletons_flagged") for e in ran)
    assert "RED FLAG" in r.summary()
