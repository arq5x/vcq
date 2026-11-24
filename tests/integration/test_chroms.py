"""``--chroms`` restricts the scan, the window plan, and every denominator."""

from __future__ import annotations

import shutil

import pytest

import vcq
from vcq.config import GRCH38
from vcq.scan.plan import plan_windows

CHROM_LENGTH = 800_000  # the tiny fixture's contig length


def test_plan_windows_keeps_only_requested_contigs():
    header = {"chr1": 5_000_000, "chr2": 3_000_000, "chrX": 4_000_000}
    regions = plan_windows(["chr1", "chr2", "chrX"], header, GRCH38, "full", None, 1_000_000, 0, chroms=["chr2"])
    assert {c for c, _, _ in regions} == {"chr2"}
    assert len(regions) == 3


def test_full_run_on_one_contig_divides_by_that_contig(tiny):
    path = tiny["modes"]["balanced"]["vcf"]
    whole = vcq.run(path, build="sim", window=200_000)
    one = vcq.run(path, build="sim", window=200_000, chroms=["chr1"])
    assert one.meta["chroms"] == ["chr1"]
    assert one.meta["autosome_mb"] == pytest.approx(CHROM_LENGTH / 1e6)
    assert one.meta["x_mb"] == 0.0
    assert 0 < one.meta["n_sites"] < whole.meta["n_sites"]
    assert one.chromosomes["names"] == ["chr1"]


def test_quick_run_samples_only_requested_contigs(tiny):
    path = tiny["modes"]["balanced"]["vcf"]
    r = vcq.run(path, build="sim", window=200_000, mode="quick", windows=2, seed=3, chroms=["chr2"])
    assert r.meta["windows_total"] == CHROM_LENGTH // 200_000
    assert r.meta["windows_scanned"] == 2
    assert r.meta["scanned_mb"] == pytest.approx(0.4)


def test_unindexed_vcf_gives_the_same_counts(tiny, tmp_path):
    path = tiny["modes"]["balanced"]["vcf"]
    bare = tmp_path / "bare.vcf.gz"
    shutil.copy(path, bare)  # no index alongside: exercises the filtered single pass
    a = vcq.run(path, build="sim", window=200_000, chroms=["chr1"])
    b = vcq.run(str(bare), build="sim", window=200_000, chroms=["chr1"])
    assert a.meta["n_sites"] == b.meta["n_sites"]
    assert a.meta["autosome_mb"] == b.meta["autosome_mb"]


def test_undeclared_contig_is_an_error(tiny):
    with pytest.raises(ValueError, match="not declared"):
        vcq.run(tiny["modes"]["balanced"]["vcf"], build="sim", chroms=["22"])


def test_excluded_contig_is_an_error(tiny):
    with pytest.raises(ValueError):
        vcq.run(tiny["modes"]["balanced"]["vcf"], build="sim", chroms=["chrY"])


def test_cli_parses_chroms_and_reports_bad_names(tiny, tmp_path, capsys):
    from vcq.cli import main

    path = tiny["modes"]["balanced"]["vcf"]
    assert (
        main(
            [
                "run",
                path,
                "--build",
                "sim",
                "--window",
                "200000",
                "--chroms",
                "chr1,chr2",
                "--out",
                str(tmp_path / "ok"),
            ]
        )
        == 0
    )
    with pytest.raises(SystemExit, match="not declared"):
        main(["run", path, "--build", "sim", "--chroms", "chr22", "--out", str(tmp_path / "bad")])


def test_record_spanning_a_window_edge_is_counted_once(tmp_path):
    """A deletion starting before a window edge must not be counted in both windows."""
    import pysam

    from vcq.scan import reader

    plain = tmp_path / "edge.vcf"
    plain.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=400>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        "chr1\t150\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\n"
        "chr1\t198\t.\tACGTAC\tA\t.\tPASS\t.\tGT\t0/1\n"  # spans 198-203, crosses 200
        "chr1\t250\t.\tC\tT\t.\tPASS\t.\tGT\t0/1\n"
    )
    path = str(tmp_path / "edge.vcf.gz")
    pysam.tabix_compress(str(plain), path, force=True)
    pysam.tabix_index(path, preset="vcf", force=True)
    windows = ["chr1:1-200", "chr1:201-400"]
    per_window = sum(1 for w in windows for _ in reader.iter_sites(path, w))
    whole = sum(1 for _ in reader.iter_sites(path))
    assert per_window == whole == 3
