"""Exome runs: every per-Mb rate, table and block is measured over the capture territory."""

from __future__ import annotations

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


def test_exome_rates_use_target_mb(tiny, tiny_kwargs, exome_run):
    r = exome_run
    genome_run = vcq.run(tiny["modes"]["balanced"]["vcf"], **tiny_kwargs | {"bundle": None})
    assert r.meta["assay"] == "exome"
    assert r.meta["autosome_mb"] == pytest.approx(0.4) and r.meta["x_mb"] == pytest.approx(0.1)
    assert r.meta["n_off_target"] > 0
    assert r.meta["n_sites"] + r.meta["n_off_target"] == genome_run.meta["n_sites"]
    assert r.meta["territory"]["targets"] == "t.bed" and r.meta["territory"]["padding"] == 0
    assert r.to_dict()["schema_version"] == 5
    # The genome run of the same file reports its assay and no off-target sites.
    assert genome_run.meta["assay"] == "genome" and genome_run.meta["n_off_target"] == 0
    assert genome_run.meta["territory"]["assay"] == "genome"
    assert genome_run.meta["autosome_mb"] == pytest.approx(1.6)


def test_exome_summary_names_the_territory(exome_run):
    text = exome_run.summary()
    assert "assay: exome, 0.4 Mb of targets (autosomes), 0.1 Mb (X)" in text
    assert "off-target" in text


def test_exome_chromosome_table_uses_target_bases(exome_run):
    """Densities per contig divide by that contig's target bases, so autosomes sit near 1."""
    table = exome_run.chromosomes
    assert set(table["names"]) == {"chr1", "chr2", "chrX"}
    ratio = np.array(table["ratio"])
    autosomes = [i for i, n in enumerate(table["names"]) if n != "chrX"]
    assert 0.5 < float(np.median(ratio[autosomes])) < 2.0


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
    assert "hemizygous" in {s.estimator for s in r.skipped}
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
    r = vcq.run(vcf, build="b37", peddy=False, assay="exome", targets=str(bed), padding=0)
    assert r.meta["autosome_mb"] == pytest.approx(0.1)
    assert r.meta["n_sites"] == 100
    assert r.meta["n_off_target"] == 100


def test_controls_outside_targets_reported(exome_run):
    controls = [e for e in exome_run.estimates if e.estimator == "controls"]
    assert controls
    details = controls[0].details
    assert details["n_outside_targets"] > 0
    assert "outside targets" in {row["status"] for row in details["table"]}
