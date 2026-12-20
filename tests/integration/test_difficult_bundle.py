"""Bundles carry the difficult-region split, and a run refuses one that split differently."""

from __future__ import annotations

import warnings
from dataclasses import replace

import numpy as np
import pytest

import vcq
import vcq.api
from vcq.config import BUILDS, SIMULATED, RunConfig, UsageError
from vcq.expectations.empirical import BUNDLE_VERSION as EMPIRICAL_VERSION
from vcq.expectations.empirical import EmpiricalProvider, build_bundle
from vcq.expectations.gnomad import build_provider
from vcq.scan.difficult import DifficultRegions
from vcq.scan.reader import iter_sites
from vcq.scan.territory import Territory

W = 200_000
#: tiny's two 800-kb autosomes.
TERRITORY = Territory.from_regions([("chr1", 1, 800_000), ("chr2", 1, 800_000)], SIMULATED)
# chr1 window 0 is a quarter difficult (150,000 main bases); chr2 window 2 wholly.
BED = "chr1\t100000\t150000\tsegdup\nchr2\t400000\t600000\tsegdup\tSD2\n"
OTHER_BED = "chr1\t100000\t160000\tsegdup\n"
DIFFICULT_MB = 0.05 + 0.2


def _write(tmp, name, text):
    path = tmp / name
    path.write_text(text)
    return str(path)


@pytest.fixture(scope="module")
def beds(tmp_path_factory):
    tmp = tmp_path_factory.mktemp("difficult_bundle")
    return _write(tmp, "d.bed", BED), _write(tmp, "other.bed", OTHER_BED), tmp


def _regions(bed):
    return DifficultRegions.from_beds([bed], SIMULATED, with_par=False)


def _gnomad_like(vcf):
    """A gnomAD-style panel whose carrier frequencies are the cohort's own.

    Each site's carrier frequency is the share of the cohort's samples with a
    non-reference call there, so gnomAD's expected calls per person in a
    window equal the cohort's observed calls per person.
    """
    panel = []
    for s in iter_sites(vcf):
        if s is None:
            continue
        carriers = int(((s.gt == 1) | (s.gt == 2)).sum())
        if carriers == 0:
            continue
        ac = round(carriers / len(s.gt) * 1_000_000)
        panel.append({"nfe": (ac, 2_000_000, 0), "variant": (s.chrom, s.pos, s.ref, s.alt)})
    return panel


@pytest.fixture(scope="module")
def gnomad(tiny, beds):
    bed, other, tmp = beds
    panel = _gnomad_like(tiny["modes"]["balanced"]["vcf"])
    paths = {}
    for name, regions in (("split", _regions(bed)), ("other", _regions(other)), ("unsplit", None)):
        paths[name] = str(tmp / f"gnomad_{name}.json")
        build_provider(panel, {"nfe": 1.0}, territory=TERRITORY, difficult=regions).save(paths[name])
    old = build_provider(panel, {"nfe": 1.0}, territory=TERRITORY)
    old.meta["bundle_version"] = 7
    old.meta.pop("difficult")
    paths["old"] = str(tmp / "gnomad_old.json")
    old.save(paths["old"])
    v9 = build_provider(panel, {"nfe": 1.0}, territory=TERRITORY)
    v8 = replace(v9, occupancy=None, cells_ti_per_mb=None, cells_tv_per_mb=None, meta={**v9.meta, "bundle_version": 8})
    paths["v8"] = str(tmp / "gnomad_v8.json")
    v8.save(paths["v8"])
    return paths


def _run(tiny, **kwargs):
    return vcq.run(tiny["modes"]["balanced"]["vcf"], build="sim", window=W, **kwargs)


@pytest.fixture(scope="module")
def split_run(tiny, beds, gnomad):
    return _run(tiny, bundle=gnomad["split"], difficult=[beds[0]])


def test_partly_difficult_window_reads_one_against_a_split_bundle(split_run):
    assert split_run.meta["difficult"]["status"] == "on"
    rows = {(r["chrom"], r["start"]): r for r in split_run.windows}
    partial = rows[("chr1", 0)]
    assert partial["main_bp"] == 150_000  # >= 5,000 main bases: kept
    # Both sides count main bases only, so the difficult quarter is no dropout.
    assert partial["ratio"] == pytest.approx(1.0, abs=0.01)
    assert partial["flag"] == ""
    autosomal = [r for r in split_run.windows if r["chrom"] != "chrX"]
    assert autosomal and all(r["ratio"] == pytest.approx(1.0, abs=0.01) for r in autosomal)
    assert ("chr2", 2 * W) not in rows  # wholly difficult


def test_chromosome_expectation_is_over_main_bases(split_run, tiny):
    table = split_run.chromosomes
    assert table["reference"] == "gnomAD per chromosome"
    for chrom in ("chr1", "chr2"):
        assert np.mean(table["ratio"][table["names"].index(chrom)]) == pytest.approx(1.0, abs=0.01)
    # chr1's expectation: its main sites' carrier frequencies over its 0.75 main Mb.
    sites = [
        s
        for s in iter_sites(tiny["modes"]["balanced"]["vcf"])
        if s is not None and s.chrom == "chr1" and not 100_000 < s.pos <= 150_000
    ]
    per_person = sum(((s.gt == 1) | (s.gt == 2)).mean() for s in sites)
    assert table["expected_per_mb"]["chr1"] == pytest.approx(per_person / 0.75, rel=1e-3)


def test_old_bundle_turns_the_shipped_split_off(tiny, beds, gnomad, monkeypatch):
    # The simulated build ships no regions; stand the BED in for a build's shipped ones.
    monkeypatch.setattr(DifficultRegions, "shipped", staticmethod(lambda genome: _regions(beds[0])))
    with pytest.warns(UserWarning, match="predates the difficult-region split"):
        r = _run(tiny, bundle=gnomad["old"])
    assert r.meta["difficult"] == {"status": "off: bundle predates the split"}
    assert "main_autosome_mb" not in r.meta["territory"]
    assert r.meta["autosome_mb"] == pytest.approx(1.6)


def test_a_version_8_bundle_runs_with_one_warning(tiny, gnomad):
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        r = _run(tiny, bundle=gnomad["v8"])
    messages = [str(w.message) for w in caught]
    assert sum("bundle version 8" in m for m in messages) == 1
    assert any("rebuild with 'vcq bundle gnomad' for both" in m for m in messages)
    assert r.meta["bundle"] == gnomad["v8"]
    # Without occupancy no site can be a blind spot; the headline says it was not checked.
    assert r.novel["status"] == "on" and r.novel["neighbourhood_checked"] is False
    assert r.novel["recurrent"]["gnomAD blind spot"]["sites"] == 0
    (absent,) = [i for i in r.headline["not_measured"] if i["key"] == "recurrent_absent"]
    assert absent["text"].endswith("gnomAD's neighbourhood not checked (bundle before version 9: rebuild)")
    assert "lie where gnomAD has no data" not in absent["text"]


@pytest.fixture
def no_scan(monkeypatch):
    """Fail if the run gets as far as relatedness or the scan."""

    def boom(*args, **kwargs):
        raise AssertionError("the bundle check must come before relatedness and the scan")

    monkeypatch.setattr(vcq.api, "scan", boom)
    monkeypatch.setattr(vcq.api, "_relatedness_and_ancestry", boom)


def test_old_bundle_with_regions_asked_for_is_refused(tiny, beds, gnomad, no_scan):
    """--difficult BED asks for regions an old bundle cannot honour: an error, not a silent turn-off."""
    with pytest.raises(UsageError, match="predates the difficult-region split") as info:
        _run(tiny, bundle=gnomad["old"], difficult=[beds[0]])
    assert "d.bed" in str(info.value)


def test_mismatched_split_is_refused_before_the_scan(tiny, beds, gnomad, no_scan):
    bed, other, _ = beds
    with pytest.raises(UsageError, match="other.bed") as info:
        _run(tiny, bundle=gnomad["other"], difficult=[bed])
    assert "d.bed" in str(info.value) and "rebuild" in str(info.value)
    # A split bundle on a run without the split: its main-only sums would meet unsplit counts.
    with pytest.raises(UsageError, match="d.bed"):
        _run(tiny, bundle=gnomad["split"], difficult=[bed], split=False)
    with pytest.raises(UsageError, match="d.bed"):
        _run(tiny, bundle=gnomad["split"])  # the simulated build ships no regions
    # An unsplit current bundle on a split run.
    with pytest.raises(UsageError, match="sets no difficult regions aside"):
        _run(tiny, bundle=gnomad["unsplit"], difficult=[bed])


def test_chroms_run_matches_a_whole_genome_bundle(tiny, beds, gnomad):
    r = _run(tiny, bundle=gnomad["split"], difficult=[beds[0]], chroms=["chr1"])
    assert r.meta["difficult"]["status"] == "on"
    whole = _regions(beds[0])
    assert r.meta["difficult"]["bundle_fingerprint"] == whole.bundle_fingerprint()
    assert r.meta["difficult"]["fingerprint"] != whole.bundle_fingerprint()  # restricted to chr1
    rows = {(w["chrom"], w["start"]): w for w in r.windows}
    assert rows[("chr1", 0)]["ratio"] == pytest.approx(1.0, abs=0.01)


def test_empirical_bundle_carries_the_split(tiny, beds):
    bed = beds[0]
    regions = _regions(bed)
    plain = build_bundle(tiny["panel"], RunConfig(genome=BUILDS["sim"]))
    split = build_bundle(tiny["panel"], RunConfig(genome=BUILDS["sim"], difficult=regions))
    assert split.meta["bundle_version"] == EMPIRICAL_VERSION == 3
    assert plain.meta["difficult"] is None
    assert split.meta["difficult"]["fingerprint"] == regions.bundle_fingerprint()
    assert split.meta["autosome_mb"] == pytest.approx(plain.meta["autosome_mb"] - DIFFICULT_MB)
    assert split.meta["territory_autosome_mb"] == pytest.approx(split.meta["autosome_mb"])
    # Variable panel sites outside the regions, over main bases.
    union = regions.union()
    main_sites = sum(
        1
        for s in iter_sites(tiny["panel"])
        if s is not None
        and s.chrom != "chrX"
        and ((s.gt == 1) | (s.gt == 2)).any()
        and not union.contains(s.chrom, s.pos)
    )
    assert split.hist_per_mb[1:].sum() * split.meta["autosome_mb"] == pytest.approx(main_sites)
    path = str(beds[2] / "empirical_split.json")
    split.save(path)
    assert EmpiricalProvider.load(path).meta["difficult"] == split.meta["difficult"]
    r = _run(tiny, bundle=path, difficult=[bed])
    assert r.meta["difficult"]["status"] == "on"
    # The tiny session bundle (unsplit, version 3 since this change) is refused by a split run.
    with pytest.raises(UsageError, match="sets no difficult regions aside"):
        _run(tiny, bundle=tiny["bundle"], difficult=[bed])


def test_region_tallies_read_one_against_the_bundle_and_leave_out_hemizygous_x(tiny, beds):
    """Observed calls per person per region match the bundle's; non-PAR X is on neither side."""
    from vcq.scan import scan
    from vcq.scan.reader import sample_names
    from vcq.scan.sketch import Pedigree

    vcf = tiny["modes"]["balanced"]["vcf"]
    bed = _write(beds[2], "x.bed", "chr1\t100000\t300000\tsegdup\nchrX\t100000\t400000\tuser\n")
    regions = _regions(bed)
    provider = build_provider(_gnomad_like(vcf), {"nfe": 1.0}, territory=TERRITORY, difficult=regions)
    expected = provider.nonref_by_region()["regions"]
    x_calls = sum(
        int(((s.gt == 1) | (s.gt == 2)).sum())
        for s in iter_sites(vcf)
        if s is not None and s.chrom == "chrX" and 100_000 < s.pos <= 400_000
    )
    assert x_calls > 0  # the X interval holds calls, so leaving them out is tested
    result = scan(vcf, Pedigree.unrelated(sample_names(vcf)), RunConfig(genome=SIMULATED, difficult=regions))
    observed = result.tallies.nonref.mean(axis=1)
    keys = [r.key for r in regions.regions]
    assert observed[keys.index("segdup")] / expected["segdup"] == pytest.approx(1.0, abs=0.01)
    assert observed[keys.index("user")] == 0 and expected["user"] == 0
    assert result.difficult.n_sites > 0 and int(result.difficult.x_het.sum() + result.difficult.x_homalt.sum()) > 0


def test_difficult_table_reads_one_against_gnomad(split_run):
    """The bundle's panel is the cohort's own calls, so every region reads one against gnomAD."""
    table = split_run.difficult
    assert table["reference"] == "gnomAD"
    rows = {r["key"]: r for r in table["rows"]}
    assert set(rows) == {"main", "segdup", "locus:SD2"}
    for row in rows.values():
        assert row["ratio"] == pytest.approx(1.0, abs=0.01), row["key"]
        assert row["expected_per_person_per_mb"] is not None
    assert rows["segdup"]["mb"] == pytest.approx(0.05) and rows["locus:SD2"]["mb"] == pytest.approx(0.2)
    for key in ("segdup", "locus:SD2"):
        assert all(i["ratio"] == pytest.approx(1.0, abs=0.01) for i in table["intervals"][key])
        assert all(b["ratio"] == pytest.approx(1.0, abs=0.01) for b in table["bins"][key] if b["ratio"] is not None)
        assert np.mean(table["samples"][key]["ratio"]) == pytest.approx(1.0, abs=0.01)


def test_chroms_run_maps_intervals_onto_the_whole_genome_bundle(tiny, beds, gnomad, tmp_path):
    bed = _write(tmp_path, "two.bed", "chr1\t100000\t150000\tsegdup\nchr2\t400000\t600000\tsegdup\n")
    vcf = tiny["modes"]["balanced"]["vcf"]
    path = str(tmp_path / "two.json")
    build_provider(_gnomad_like(vcf), {"nfe": 1.0}, territory=TERRITORY, difficult=_regions(bed)).save(path)
    r = _run(tiny, bundle=path, difficult=[bed], chroms=["chr2"])
    segdup = r.difficult["rows"][1]
    assert segdup["mb"] == pytest.approx(0.2)  # chr2's interval only
    assert segdup["ratio"] == pytest.approx(1.0, abs=0.01)
    [interval] = r.difficult["intervals"]["segdup"]
    assert (interval["chrom"], interval["start"]) == ("chr2", 400_000)
    assert interval["ratio"] == pytest.approx(1.0, abs=0.01)
