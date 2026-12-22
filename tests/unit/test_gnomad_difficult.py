"""A gnomAD bundle built with difficult regions keeps main sums and per-region sums apart."""

from __future__ import annotations

import numpy as np
import pytest

from vcq.config import SIMULATED, UsageError
from vcq.expectations.base import check_difficult
from vcq.expectations.gnomad import BUNDLE_VERSION, GnomadProvider, build_provider
from vcq.scan.difficult import DifficultRegions
from vcq.scan.territory import Territory

TERRITORY = Territory.from_regions([("chr1", 1, 1_000_000), ("chr2", 1, 1_000_000)], SIMULATED)
# A segdup with two intervals (one on each contig) and a named locus inside the chr1 one.
BED = "chr1\t100000\t300000\tsegdup\nchr2\t500000\t600000\tsegdup\nchr1\t150000\t160000\tlocus\tL1\n"


@pytest.fixture
def regions(tmp_path):
    path = tmp_path / "d.bed"
    path.write_text(BED)
    return DifficultRegions.from_beds([str(path)], SIMULATED, with_par=False)


def _site(chrom, pos, afr, nfe, total=None):
    site = {"afr": (afr, 2000, 0), "nfe": (nfe, 2000, 0), "variant": (chrom, pos, "A", "G")}
    if total is not None:
        site["total"] = (total, 4000, 0)
    return site


def _sites():
    rng = np.random.default_rng(1)
    out = []
    for chrom in ("chr1", "chr2"):
        for pos in rng.choice(np.arange(1, 1_000_000), size=400, replace=False):
            ac = int(rng.integers(1, 200))
            out.append(_site(chrom, int(pos), ac, ac // 2 + 1, total=1 if ac == 1 else ac + 50))
    out.append({"variant": ("chr1", 155_000, "A", "T"), "filtered": True})
    return out


def _in(regions, site):
    return regions.union().contains(*site["variant"][:2])


def test_main_sums_leave_out_difficult_sites(regions):
    sites = _sites()
    split = build_provider(sites, {"afr": 0.5, "nfe": 0.5}, TERRITORY, difficult=regions)
    main = TERRITORY.subtract(regions.union())
    outside = [s for s in sites if not _in(regions, s)]
    # The same bundle built from main sites only, over main bases.
    ref = build_provider(outside, {"afr": 0.5, "nfe": 0.5}, main)
    assert split.meta["bundle_version"] == BUNDLE_VERSION == 10
    assert split.meta["callable_mb"] == pytest.approx(main.autosome_mb) == pytest.approx(2.0 - 0.3)
    assert split.meta["territory_autosome_mb"] == pytest.approx(main.autosome_mb)
    assert split.meta["n_sites"] == ref.meta["n_sites"]
    for key in ("het", "homalt", "p", "pp", "private", "people", "by_contig", "by_window"):
        assert np.allclose(split.sums[key], ref.sums[key]), key
    assert split.meta["by_window_keys"] == ref.meta["by_window_keys"]
    assert np.allclose(split.cells_per_mb, ref.cells_per_mb)
    assert np.allclose(split.q, ref.q)
    assert split.nonref_per_mb_by_contig() == pytest.approx(ref.nonref_per_mb_by_contig())
    assert split.novel_per_mb == pytest.approx(ref.novel_per_mb)
    # Difficult sites stay known, so novelty and gnomAD status work everywhere.
    assert split.n_known() == len(sites)
    assert split.index.counts()["filtered"] == 1
    assert split.meta["difficult"]["fingerprint"] == regions.bundle_fingerprint()
    assert split.meta["difficult"]["sources"] == list(regions.sources)


def test_unsplit_bundle_records_no_regions():
    provider = build_provider(_sites(), {"afr": 0.5, "nfe": 0.5}, TERRITORY)
    assert provider.meta["difficult"] is None
    assert provider.nonref_by_region() is None


def test_region_sums_per_person(regions, tmp_path):
    sites = _sites()
    provider = build_provider(sites, {"afr": 0.5, "nfe": 0.5}, TERRITORY, difficult=regions)
    keys = [r.key for r in regions.regions]
    assert keys == ["segdup", "locus:L1"]
    regions_q = {k: 0.0 for k in keys}
    intervals: dict = {}
    bins: dict = {}
    afr_segdup = 0.0
    for s in sites:
        if s.get("filtered"):
            continue
        chrom, pos = s["variant"][:2]
        q = (s["afr"][0] / 1000 + s["nfe"][0] / 1000) / 2
        for key, width, spans in (
            ("segdup", 100_000, [("1", 100_001, 300_000), ("2", 500_001, 600_000)]),
            ("locus:L1", 10_000, [("1", 150_001, 160_000)]),
        ):
            for i, (core, start, end) in enumerate(spans):
                if chrom[3:] == core and start <= pos <= end:
                    regions_q[key] += q
                    intervals[(key, i)] = intervals.get((key, i), 0.0) + q
                    b = (key, core, (pos - 1) // width)
                    bins[b] = bins.get(b, 0.0) + q
                    if key == "segdup":
                        afr_segdup += s["afr"][0] / 1000
    expected = provider.nonref_by_region()
    assert expected["regions"] == pytest.approx(regions_q)
    assert expected["intervals"] == pytest.approx(intervals)
    assert expected["bins"] == pytest.approx(bins)
    assert provider.nonref_by_region("afr")["regions"]["segdup"] == pytest.approx(afr_segdup)
    # Saved and loaded, the same.
    path = str(tmp_path / "g")
    provider.save(path)
    loaded = GnomadProvider.load(path)
    for part in ("regions", "intervals", "bins"):
        assert loaded.nonref_by_region()[part] == pytest.approx(expected[part])
    assert loaded.meta["difficult"] == provider.meta["difficult"]


def _meta(version, difficult, kind="gnomad"):
    return {"bundle_kind": kind, "bundle_version": version, "difficult": difficult}


def test_check_difficult(regions, tmp_path):
    split_meta = _meta(8, {"fingerprint": regions.bundle_fingerprint(), "sources": ["bundle.bed"]})
    assert check_difficult(split_meta, regions) == "on"
    assert check_difficult(_meta(8, None), None) == "on"
    # A --chroms run restricts the regions; the bundle fingerprint is the whole set's.
    restricted = regions.restricted(regions.union().covering(["chr1"]))
    assert check_difficult(split_meta, restricted) == "on"
    # Bundles from before the split.
    assert check_difficult(_meta(7, None), regions) == "off"
    assert check_difficult({"bundle_version": 2}, regions) == "off"
    assert check_difficult({"bundle_version": 3, "difficult": None}, None) == "on"
    with pytest.raises(UsageError, match="bundle.bed.*d.bed|d.bed.*bundle.bed"):
        check_difficult(_meta(8, {"fingerprint": "other", "sources": ["bundle.bed"]}), regions)
    with pytest.raises(UsageError, match="--no-difficult|sets no difficult"):
        check_difficult(split_meta, None)
    with pytest.raises(UsageError, match="sets no difficult regions aside"):
        check_difficult(_meta(8, None), regions)
