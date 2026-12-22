"""Exome runs: every per-Mb rate, table and block is measured over the capture territory."""

from __future__ import annotations

import warnings

import numpy as np
import pytest

import vcq
from vcq.config import GRCH37, UsageError


@pytest.fixture(scope="module")
def bed(tmp_path_factory):
    """Targets on the tiny dataset: 0.2 Mb on each autosome and 0.1 Mb on X (0-based BED)."""
    path = tmp_path_factory.mktemp("targets") / "t.bed"
    path.write_text("chr1\t100000\t300000\nchr2\t100000\t300000\nchrX\t400000\t500000\n")
    return str(path)


@pytest.fixture(scope="module")
def exome_run(tiny, tiny_kwargs, bed):
    return vcq.run(tiny["modes"]["balanced"]["vcf"], **tiny_kwargs | {"bundle": None},
                   assay="exome", targets=bed, padding=0)


@pytest.fixture(scope="module")
def genome_run(tiny, tiny_kwargs):
    return vcq.run(tiny["modes"]["balanced"]["vcf"], **tiny_kwargs | {"bundle": None})


def test_exome_rates_use_target_mb(exome_run, genome_run):
    r = exome_run
    assert r.meta["assay"] == "exome"
    assert r.meta["autosome_mb"] == pytest.approx(0.4) and r.meta["x_mb"] == pytest.approx(0.1)
    assert r.meta["n_off_target"] > 0
    assert r.meta["n_sites"] + r.meta["n_off_target"] == genome_run.meta["n_sites"]
    assert r.meta["territory"]["targets"] == "t.bed" and r.meta["territory"]["padding"] == 0
    assert r.to_dict()["schema_version"] == 21
    # The genome run of the same file reports its assay and no off-target sites.
    assert genome_run.meta["assay"] == "genome" and genome_run.meta["n_off_target"] == 0
    assert genome_run.meta["territory"]["assay"] == "genome"
    assert genome_run.meta["autosome_mb"] == pytest.approx(1.6)


def test_off_target_fraction_counts_both_slices(tiny, tiny_kwargs, bed, genome_run, tmp_path):
    """Records in targets inside a difficult region are on target: the denominator holds every scanned record."""
    difficult = tmp_path / "d.bed"
    difficult.write_text("chr1\t100000\t200000\tsegdup\n")  # half of chr1's targets
    r = vcq.run(
        tiny["modes"]["balanced"]["vcf"],
        **tiny_kwargs | {"bundle": None},
        assay="exome",
        targets=bed,
        padding=0,
        difficult=[str(difficult)],
    )
    assert r.meta["difficult"]["status"] == "on"
    total = genome_run.meta["n_sites"]  # every record, none off target, no split
    assert r.meta["n_sites"] + r.meta["n_off_target"] < total  # meta.n_sites is the main slice only
    assert r.meta["off_target_fraction"] == pytest.approx(r.meta["n_off_target"] / total)


def test_exome_summary_names_the_territory(exome_run):
    text = exome_run.summary()
    assert "assay: exome, 0.4 Mb of targets (autosomes), 0.1 Mb (X)" in text
    assert "off-target" in text


def test_exome_chromosome_table_uses_target_bases(exome_run, genome_run):
    """Per-contig densities divide by target bases: the exome's density per Mb matches the genome's.

    The simulation spreads variants uniformly, so calls per target Mb equal
    calls per genome Mb; a whole-contig denominator would make the exome's
    a quarter of the genome's (0.2 of 0.8 Mb per autosome).
    """
    table = exome_run.chromosomes
    assert set(table["names"]) == {"chr1", "chr2", "chrX"}
    for chrom in ("chr1", "chr2"):
        ratio = exome_run.chromosomes["expected_per_mb"][chrom] / genome_run.chromosomes["expected_per_mb"][chrom]
        assert 0.75 < ratio < 1.33, chrom


def test_exome_rejects_sampled_modes(tiny, bed):
    with pytest.raises(UsageError, match="--mode full"):
        vcq.run(tiny["modes"]["balanced"]["vcf"], build="sim", assay="exome", targets=bed, mode="quick")


@pytest.mark.parametrize("kw", [
    dict(assay="exome"),
    dict(targets="x.bed"),
    dict(assay="wgs"),
    dict(assay="exome", targets="b", padding=-1),
])
def test_assay_argument_errors(tiny, kw):
    with pytest.raises(UsageError):
        vcq.run(tiny["modes"]["balanced"]["vcf"], build="sim", **kw)


def test_targets_sharing_no_contig_is_an_error(tiny, tmp_path):
    path = tmp_path / "other.bed"
    path.write_text("chr7\t100\t200\n")
    with pytest.raises(UsageError, match="share no contig"):
        vcq.run(tiny["modes"]["balanced"]["vcf"], build="sim", peddy=False, assay="exome",
                targets=str(path))


def test_exome_without_x_records_has_zero_x_mb(tiny, tmp_path):
    """Targets on chr1 and X, but a run over chr1 only: X contributes nothing and hemizygous skips."""
    path = tmp_path / "t.bed"
    path.write_text("chr1\t100000\t300000\nchrX\t400000\t500000\n")
    r = vcq.run(tiny["modes"]["balanced"]["vcf"], build="sim", pedigree=tiny["ped"], peddy=False,
                window=200_000, assay="exome", targets=str(path), padding=0, chroms=["chr1"])
    assert r.meta["x_mb"] == 0
    assert r.meta["autosome_mb"] == pytest.approx(0.2)
    # meta.territory reports the whole BED and the part the run covered.
    territory = r.meta["territory"]
    assert territory["autosome_mb"] == pytest.approx(0.2) and territory["x_mb"] == 0
    assert territory["full_autosome_mb"] == pytest.approx(0.2) and territory["full_x_mb"] == pytest.approx(0.1)
    assert territory["full_x_mb"] > territory["x_mb"]
    # The VCF has X; the run left it out, so the reason must not blame the VCF.
    assert {s.estimator: s.reason for s in r.skipped}["hemizygous"] == "no X chromosome in this run"
    # The full fingerprint still covers X, so a bundle built on the whole BED matches.
    assert r.meta["territory"]["full_fingerprint"] != r.meta["territory"]["fingerprint"]


def test_exome_run_unprefixed_vcf_with_chr_bed(tmp_path):
    """A b37 VCF (``1``) with a UCSC BED (``chr1``) matches by core name."""
    from vcq.simulate import _write_vcf

    lengths = {"1": GRCH37.reference_lengths["chr1"], "X": GRCH37.reference_lengths["chrX"]}
    rng = np.random.default_rng(0)
    rows = [("1", 1_000_000 + 1000 * i, "A", "G", rng.integers(0, 3, size=3).astype(np.int8), None, None)
            for i in range(200)]
    vcf = str(tmp_path / "b37.vcf.gz")
    _write_vcf(vcf, ["a", "b", "c"], lengths, rows, with_ad=False)
    bed = tmp_path / "t.bed"
    bed.write_text("chr1\t1000000\t1100000\n")
    # split=False: the shipped difficult regions overlap the target, and this test is about naming.
    r = vcq.run(vcf, build="b37", peddy=False, assay="exome", targets=str(bed), padding=0, split=False)
    assert r.meta["autosome_mb"] == pytest.approx(0.1)
    assert r.meta["n_sites"] == 100
    assert r.meta["n_off_target"] == 100


def test_controls_outside_targets_reported(exome_run):
    controls = [e for e in exome_run.estimates if e.estimator == "controls"]
    assert controls
    details = controls[0].details
    assert details["n_outside_targets"] > 0
    assert "outside targets" in {row["status"] for row in details["table"]}


def test_sampled_genome_tables_keep_whole_contig_lengths(tiny, tiny_kwargs, monkeypatch):
    """Quick mode's chromosome and expectation tables divide by whole contigs, as before territories.

    Only the per-Mb rates use the sampled windows (decision 0005); the tables
    keep their pre-territory denominators so genome numbers do not change.
    """
    from vcq import api

    seen = {}
    for name in ("_chromosome_table", "_with_expectations"):
        original = getattr(api, name)

        def spy(*args, _name=name, _original=original, **kwargs):
            seen[_name] = dict(args[2])
            return _original(*args, **kwargs)

        monkeypatch.setattr(api, name, spy)
    r = vcq.run(tiny["modes"]["balanced"]["vcf"], **tiny_kwargs, mode="quick", windows=4, seed=1)
    assert r.meta["autosome_mb"] < 1.6  # the rates do use the sampled windows
    whole = {"chr1": 800_000, "chr2": 800_000, "chrX": 800_000}
    for name in ("_chromosome_table", "_with_expectations"):
        assert seen[name] and seen[name] == {k: whole[k] for k in seen[name]}


def _sparse_vcf(tmp_path, n):
    """``n`` records 1 kb apart on b37 chr1: far too few to say anything about the assay."""
    from vcq.simulate import _write_vcf

    lengths = {"1": GRCH37.reference_lengths["chr1"]}
    rng = np.random.default_rng(0)
    rows = [("1", 1_000_000 + 1000 * i, "A", "G", rng.integers(0, 3, size=3).astype(np.int8), None, None)
            for i in range(n)]
    vcf = str(tmp_path / "sparse.vcf.gz")
    _write_vcf(vcf, ["a", "b", "c"], lengths, rows, with_ad=False)
    return vcf


def _assay_warnings(caught):
    return [w for w in caught if "1-kb bins" in str(w.message)]


def test_off_target_warning(tiny, tmp_path):
    bed = tmp_path / "t.bed"
    bed.write_text("chr1\t0\t8000\n")  # 1% of the 800-kb chr1
    with pytest.warns(UserWarning, match="outside the targets"):
        r = vcq.run(tiny["modes"]["balanced"]["vcf"], build="sim", pedigree=tiny["ped"], peddy=False,
                    window=200_000, assay="exome", targets=str(bed), padding=0)
    assert r.meta["off_target_fraction"] > 0.10
    assert r.meta["kb_occupancy"] is None  # bins over target kb would exceed 1


def test_assay_warning_needs_enough_sites(tmp_path):
    import warnings

    vcf = _sparse_vcf(tmp_path, 50)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        r = vcq.run(vcf, build="b37", peddy=False)
    assert not _assay_warnings(caught)
    assert r.meta["kb_occupancy"] < 0.25


def test_tiny_genome_run_has_no_assay_warning(tiny, tiny_kwargs):
    import warnings

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        r = vcq.run(tiny["modes"]["balanced"]["vcf"], **tiny_kwargs | {"bundle": None})
    assert not _assay_warnings(caught)
    assert r.meta["off_target_fraction"] is None


def test_exome_bundle_accepted_under_chroms(tiny, tiny_kwargs, bed, tmp_path):
    from vcq.config import BUILDS, RunConfig
    from vcq.expectations.empirical import build_bundle
    from vcq.scan.territory import Territory

    path = str(tmp_path / "exome.json")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        build_bundle(tiny["panel"], RunConfig(genome=BUILDS["sim"]),
                     Territory.from_bed(bed, 0, BUILDS["sim"])).save(path)
        result = vcq.run(tiny["modes"]["balanced"]["vcf"], **tiny_kwargs | {"bundle": path},
                         assay="exome", targets=bed, padding=0, chroms=["chr1"])
    assert result.meta["assay"] == "exome"


def test_mismatched_bundle_is_an_error(tiny, tiny_kwargs, bed, tmp_path):
    other = tmp_path / "other.bed"
    other.write_text("chr1\t100000\t400000\nchr2\t100000\t300000\n")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        from vcq.expectations.base import load_provider

        assert load_provider(tiny_kwargs["bundle"]).meta.get("assay", "genome") == "genome"
        with pytest.raises(UsageError, match="vcq bundle build"):
            vcq.run(tiny["modes"]["balanced"]["vcf"], **tiny_kwargs,  # genome bundle in tiny_kwargs
                    assay="exome", targets=bed, padding=0)
        from vcq.config import BUILDS, RunConfig
        from vcq.expectations.empirical import build_bundle
        from vcq.scan.territory import Territory

        path = str(tmp_path / "exome.json")
        build_bundle(tiny["panel"], RunConfig(genome=BUILDS["sim"]),
                     Territory.from_bed(str(other), 0, BUILDS["sim"])).save(path)
        with pytest.raises(UsageError, match="vcq bundle build"):
            vcq.run(tiny["modes"]["balanced"]["vcf"], **tiny_kwargs | {"bundle": path},
                    assay="exome", targets=bed, padding=0)


def test_mismatched_bundle_fails_before_the_scan(tiny, tiny_kwargs, bed, monkeypatch):
    def no_scan(*args, **kwargs):
        raise AssertionError("scan ran before the bundle was checked")

    monkeypatch.setattr("vcq.api.scan", no_scan)
    # tiny_kwargs carries a genome bundle; the run is an exome.
    with pytest.raises(UsageError, match="expectations bundle"):
        vcq.run(tiny["modes"]["balanced"]["vcf"], **tiny_kwargs, assay="exome", targets=bed, padding=0)
