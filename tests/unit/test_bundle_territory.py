"""Bundles record the territory they were built over, and a run checks it."""

from __future__ import annotations

import json
import warnings

import numpy as np
import pytest
from legacy_bundles import save_legacy

from vcq.config import BUILDS, SIMULATED, RunConfig, UsageError
from vcq.expectations.base import check_bundle, territory_meta
from vcq.expectations.empirical import EmpiricalProvider, build_bundle
from vcq.expectations.gnomad import BUNDLE_KIND, GnomadProvider, build_provider
from vcq.scan.territory import Territory


def _bed(tmp_path, name, text):
    path = tmp_path / name
    path.write_text(text)
    return str(path)


def _exome(tmp_path, text="chr1\t100000\t300000\nchr2\t100000\t300000\n", name="a.bed", padding=0):
    return Territory.from_bed(_bed(tmp_path, name, text), padding, SIMULATED)


def _genome():
    return Territory.from_regions([("chr1", 1, 800_000)], SIMULATED)


def test_genome_bundle_on_genome_run_passes():
    check_bundle(territory_meta(_genome()), _genome())


def test_old_meta_without_assay_is_genome():
    check_bundle({"bundle_version": 1}, _genome())


def test_exome_bundle_on_genome_run_advises_the_exome_flags(tmp_path):
    with pytest.raises(UsageError, match=r"--assay exome --targets a\.bed --padding 0") as err:
        check_bundle(territory_meta(_exome(tmp_path)), _genome())
    assert "genome bundle" in str(err.value)


def test_genome_bundle_on_exome_run_raises(tmp_path):
    with pytest.raises(UsageError, match="vcq bundle build"):
        check_bundle(territory_meta(_genome()), _exome(tmp_path))


def test_gnomad_bundle_advice_does_not_name_panel_build(tmp_path):
    meta = {**territory_meta(_genome()), "bundle_kind": BUNDLE_KIND}
    with pytest.raises(UsageError, match="docs/expectations/gnomad.md") as err:
        check_bundle(meta, _exome(tmp_path))
    assert "--panel" not in str(err.value)


def test_exome_bundle_without_fingerprint_says_so(tmp_path):
    meta = {"assay": "exome", "targets": "a.bed", "padding": 0}
    with pytest.raises(UsageError, match="no target fingerprint"):
        check_bundle(meta, _exome(tmp_path))


def test_exome_bundle_with_other_fingerprint_raises(tmp_path):
    other = _exome(tmp_path, "chr1\t100000\t400000\n", "b.bed")
    with pytest.raises(UsageError, match="vcq bundle build") as err:
        check_bundle(territory_meta(other), _exome(tmp_path))
    assert "a.bed" in str(err.value) and "b.bed" in str(err.value)


def test_exome_bundle_with_same_fingerprint_passes(tmp_path):
    check_bundle(territory_meta(_exome(tmp_path)), _exome(tmp_path))
    # A run restricted to one contig still matches: the full fingerprint is kept.
    check_bundle(territory_meta(_exome(tmp_path)), _exome(tmp_path).covering({"chr1"}))


def test_territory_meta_fields(tmp_path):
    meta = territory_meta(_exome(tmp_path, padding=10))
    assert meta["assay"] == "exome" and meta["padding"] == 10 and meta["targets"] == "a.bed"
    assert meta["territory_autosome_mb"] == pytest.approx(0.400020, abs=1e-4)
    g = territory_meta(_genome())
    assert g["assay"] == "genome" and g["padding"] is None and g["targets"] is None


def test_empirical_exome_bundle_divides_by_target_mb(tiny, tmp_path):
    cfg = RunConfig(genome=BUILDS["sim"])
    genome = build_bundle(tiny["panel"], cfg)
    targets = _exome(tmp_path)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        exome = build_bundle(tiny["panel"], cfg, targets)
    assert exome.meta["assay"] == "exome"
    assert exome.meta["territory_autosome_mb"] == pytest.approx(0.4)
    assert exome.meta["territory_fingerprint"] == targets.fingerprint()
    # The simulation spreads variants uniformly, so per target Mb matches per genome Mb;
    # dividing by the whole genome would have made the exome's rate a quarter of it.
    assert 0.75 < exome.nonref_per_mb() / genome.nonref_per_mb() < 1.33


def test_old_bundle_versions_load(tmp_path):
    emp = tmp_path / "e.json"
    emp.write_text(json.dumps({"meta": {"bundle_version": 1}, "nonref_per_mb": 1.5,
                               "hist_per_mb": [0.0, 2.0, 1.0]}))
    assert EmpiricalProvider.load(str(emp)).nonref_per_mb() == 1.5
    sites = [{"a": (1, 2000, 0)}] * 3
    new = build_provider(sites, {"a": 1.0}, territory=_genome())
    path = tmp_path / "g.json"
    save_legacy(new, str(path), 9)
    data = json.loads(path.read_text())
    data["meta"]["bundle_version"] = 2
    for key in ("assay", "territory_fingerprint", "territory_autosome_mb", "padding", "targets"):
        data["meta"].pop(key, None)
    path.write_text(json.dumps(data))
    old = GnomadProvider.load(str(path))
    check_bundle(old.meta, _genome())


def test_gnomad_provider_records_territory(tmp_path):
    t = _exome(tmp_path)
    p = build_provider([{"a": (1, 2000, 0)}] * 3, {"a": 1.0}, territory=t)
    assert p.meta["callable_mb"] == pytest.approx(0.4)
    assert p.meta["assay"] == "exome" and p.meta["territory_fingerprint"] == t.fingerprint()
    assert p.with_weights({"a": 1.0}).meta["territory_fingerprint"] == t.fingerprint()
    assert np.isfinite(p.nonref_per_mb())


def test_territory_equality_is_identity_and_mb_is_cached(tmp_path):
    a, b = _exome(tmp_path), _exome(tmp_path)
    assert a == a and a != b  # no array comparison, so no ValueError
    assert "autosome_mb" not in a.__dict__
    assert a.autosome_mb > 0 and "autosome_mb" in a.__dict__  # cached after first use


def test_gzipped_bed_is_a_usage_error(tmp_path):
    import gzip

    path = tmp_path / "t.bed.gz"
    with gzip.open(path, "wt") as fh:
        fh.write("chr1\t0\t1000\n")
    with pytest.raises(UsageError, match="decompress"):
        Territory.from_bed(str(path), 0, SIMULATED)
    renamed = tmp_path / "t.bed"
    renamed.write_bytes(path.read_bytes())  # magic bytes, no .gz suffix
    with pytest.raises(UsageError, match="decompress"):
        Territory.from_bed(str(renamed), 0, SIMULATED)
