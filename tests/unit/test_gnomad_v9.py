"""gnomAD bundle version 9 features: occupancy past the territory, transition densities per cell.

Since version 10 occupancy comes from the variant index; version 9 files still load.
"""

from __future__ import annotations

import json
from dataclasses import replace

import numpy as np
import pytest
from legacy_bundles import save_legacy
from scipy.stats import binom

from vcq.config import SIMULATED
from vcq.expectations.gnomad import (
    BUNDLE_VERSION,
    OCCUPANCY_BIN,
    OCCUPANCY_MARGIN,
    GnomadProvider,
    build_provider,
)
from vcq.expectations.variant_index import FILTERED, MARGIN, PASS
from vcq.scan.territory import Territory

TERRITORY = Territory.from_regions([("chr1", 1000, 2000)], SIMULATED)
ONE_MB = Territory.from_regions([("chr1", 1, 1_000_000)], SIMULATED)


def _pass(pos, ref="A", alt="G", ac=3, an=2000, hom=0, chrom="chr1"):
    return {"nfe": (ac, an, hom), "variant": (chrom, pos, ref, alt)}


def _margin_sites():
    return [
        _pass(1500),
        # Outside the territory, in the margin: occupancy only.
        {"variant": ("chr1", 2150, "C", "T"), "filtered": True},
        _pass(2190, "C", "T"),
        _pass(850, "G", "A"),
    ]


@pytest.fixture
def margin_provider():
    return build_provider(_margin_sites(), {"nfe": 1.0}, TERRITORY, min_people=10, margin=OCCUPANCY_MARGIN)


def test_constants():
    assert (OCCUPANCY_BIN, OCCUPANCY_MARGIN, BUNDLE_VERSION) == (10, 200, 10)


def test_occupancy_reaches_past_the_territory(margin_provider):
    p = margin_provider
    assert p.gnomad_within("chr1", np.array([1990]), 200).tolist() == [True]  # sees 2150 and 2190
    assert p.meta["n_sites"] == 1  # only 1500 enters the sums
    assert p.meta["n_filtered"] == 0
    lookup = p.variant_lookup()
    assert lookup.status("chr1", 2150, "C", "T") == 0
    assert lookup.status("chr1", 2190, "C", "T") == 0
    assert lookup.status("chr1", 1500, "A", "G") == PASS
    assert p.index.counts() == {"pass": 1, "filtered": 0, "margin": 3}
    # Every record read, margin included, marks occupancy.
    for x in (850, 1500, 2150, 2190):
        assert p.gnomad_within("chr1", np.array([x]), 0).tolist() == [True]
    assert p.gnomad_within("chr1", np.array([1700]), 0).tolist() == [False]
    # Only the in-territory site's cell has a transition.
    assert p.cells_ti_per_mb.sum() * TERRITORY.autosome_mb == pytest.approx(1.0)
    assert p.cells_tv_per_mb.sum() == 0.0


def test_gnomad_within_reads_bins_overlapping_the_window(margin_provider):
    p = margin_provider
    # 1500 lies in bin 149, which covers 1491-1500.
    hits = p.gnomad_within("chr1", np.array([1200, 1480, 1481, 1510, 1511]), 10)
    assert hits.tolist() == [False, False, True, True, False]
    assert p.gnomad_within("1", np.array([1500]), 0).tolist() == [True]


def test_gnomad_within_is_unknown_on_a_contig_the_bundle_did_not_read(margin_provider):
    assert margin_provider.meta["occupancy_contigs"] == ["1"]
    assert margin_provider.gnomad_within("chr2", np.array([1500]), 200) is None


def test_gnomad_within_is_false_on_a_read_contig_with_no_record():
    both = Territory.from_regions([("chr1", 1000, 2000), ("chr2", 1000, 2000)], SIMULATED)
    p = build_provider(_margin_sites(), {"nfe": 1.0}, both, min_people=10, margin=OCCUPANCY_MARGIN)
    assert p.gnomad_within("chr2", np.array([1500]), 200).tolist() == [False]


def test_gnomad_within_falls_back_to_the_bundle_contigs(margin_provider):
    meta = {k: v for k, v in margin_provider.meta.items() if k != "occupancy_contigs"}
    p = replace(margin_provider, meta={**meta, "contigs": ["chr1"]})
    assert p.gnomad_within("chr2", np.array([1500]), 200) is None
    assert p.gnomad_within("chr1", np.array([1500]), 0).tolist() == [True]


def test_without_margin_every_site_enters_as_before():
    p = build_provider(_margin_sites(), {"nfe": 1.0}, TERRITORY, min_people=10)
    assert p.meta["n_sites"] == 3 and p.meta["n_filtered"] == 1
    assert p.variant_lookup().status("chr1", 2150, "C", "T") == FILTERED
    assert p.index.counts()["margin"] == 0 and MARGIN == 3


def _ti_tv_sites():
    rare = dict(ac=2, an=20_000)  # carrier frequency 2e-4
    common = dict(ac=4000, an=20_000)  # carrier frequency 0.4
    return [
        _pass(10, "A", "G", **rare),
        _pass(20, "G", "A", **rare),
        _pass(30, "C", "T", **rare),
        _pass(40, "A", "C", **rare),
        _pass(50, "T", "C", **common),
        _pass(60, "G", "T", **common),
        # An indel is in the spectrum but is neither a transition nor a transversion.
        _pass(70, "A", "AT", **common),
    ]


def test_singleton_ti_fraction_weights_cells_by_singletons():
    p = build_provider(_ti_tv_sites(), {"nfe": 1.0}, ONE_MB)
    single_rare, single_common = binom.pmf(1, 50, 2e-4), binom.pmf(1, 50, 0.4)
    ti = 3 * single_rare + 1 * single_common
    tv = 1 * single_rare + 1 * single_common
    assert p.singleton_ti_fraction(50) == pytest.approx(ti / (ti + tv), rel=1e-6)
    assert p.cells_ti_per_mb.shape == p.cells_per_mb.shape == p.cells_tv_per_mb.shape
    assert p.cells_ti_per_mb.sum() == pytest.approx(4.0) and p.cells_tv_per_mb.sum() == pytest.approx(2.0)


def test_carrier_spectrum_takes_another_density():
    p = build_provider(_ti_tv_sites(), {"nfe": 1.0}, ONE_MB)
    both = p.carrier_spectrum(50, density=p.cells_ti_per_mb) + p.carrier_spectrum(50, density=p.cells_tv_per_mb)
    snv_only = replace(p, cells_per_mb=p.cells_ti_per_mb + p.cells_tv_per_mb)
    np.testing.assert_allclose(both, snv_only.carrier_spectrum(50))


def test_with_weights_carries_the_new_fields(margin_provider):
    q = margin_provider.with_weights({"nfe": 1.0})
    assert q.index is margin_provider.index
    assert q.cells_ti_per_mb is margin_provider.cells_ti_per_mb
    assert q.cells_tv_per_mb is margin_provider.cells_tv_per_mb


def test_version_10_round_trips(tmp_path, margin_provider):
    p = margin_provider
    path = str(tmp_path / "b")
    p.save(path)
    q = GnomadProvider.load(path)
    assert q.meta["bundle_version"] == 10
    assert q.index.counts() == p.index.counts()
    np.testing.assert_allclose(q.cells_ti_per_mb, p.cells_ti_per_mb)
    np.testing.assert_allclose(q.cells_tv_per_mb, p.cells_tv_per_mb)
    probe = np.array([840, 850, 1200, 1500, 1990, 2150, 2190, 2500])
    for d in (0, 10, 200):
        assert q.gnomad_within("chr1", probe, d).tolist() == p.gnomad_within("chr1", probe, d).tolist()
    assert q.gnomad_within("chr1", np.array([1990]), 200).tolist() == [True]


def _v9(tmp_path, provider):
    sites = _margin_sites()
    known = [s["variant"] for s in sites if TERRITORY.contains(*s["variant"][:2])]
    path = str(tmp_path / "b.json")
    save_legacy(provider, path, 9, known=known, filtered=[],
                occupancy=[s["variant"][:2] for s in sites])
    return path


def test_version_9_bundles_still_load(tmp_path, margin_provider):
    q = GnomadProvider.load(_v9(tmp_path, margin_provider))
    assert q.meta["bundle_version"] == 9 and q.index is None
    assert q.occupancy["1"].dtype == np.uint32
    assert q.gnomad_within("chr1", np.array([1990]), 200).tolist() == [True]
    probe = np.array([840, 850, 1200, 1500, 1990, 2150, 2190, 2500])
    for d in (0, 10, 200):
        assert q.gnomad_within("chr1", probe, d).tolist() == margin_provider.gnomad_within("chr1", probe, d).tolist()
    assert q.variant_lookup().status("chr1", 1500, "A", "G") == PASS


def test_missing_occupancy_file_is_an_error(tmp_path, margin_provider):
    path = _v9(tmp_path, margin_provider)
    (tmp_path / "b.json.occupancy.npz").unlink()
    with pytest.raises(ValueError, match="occupancy"):
        GnomadProvider.load(path)


@pytest.fixture
def v8_bundle_path(tmp_path):
    p = build_provider(_ti_tv_sites(), {"nfe": 1.0}, ONE_MB)
    path = save_legacy(p, str(tmp_path / "v8.json"), 8)
    with open(path) as handle:
        data = json.load(handle)
    assert "cells_ti_per_mb" not in data and "occupancy_file" not in data["meta"]
    return path


def test_version_8_bundle_loads_without_new_fields(v8_bundle_path):
    q = GnomadProvider.load(v8_bundle_path)
    assert q.meta["bundle_version"] == 8
    assert q.occupancy is None and q.singleton_ti_fraction(50) is None
    assert q.cells_ti_per_mb is None and q.cells_tv_per_mb is None
    assert q.gnomad_within("chr1", np.array([5]), 200) is None
    assert q.carrier_spectrum(50).shape == (51,)
