"""``--difficult``, ``--no-difficult`` and ``vcq regions`` on the command line."""

from __future__ import annotations

import json
import os
import warnings

import pytest

from vcq.cli import main
from vcq.config import BUILDS
from vcq.scan.difficult import CATEGORIES, DifficultRegions
from vcq.scan.territory import Territory

# chr1 window 1 is wholly difficult (a segdup); chr2 holds a named locus.
BED = "chr1\t200000\t400000\tsegdup\nchr2\t500000\t600000\tlocus\tTESTLOC\tTest locus\n"


@pytest.fixture(scope="module")
def bed(tmp_path_factory):
    path = tmp_path_factory.mktemp("cli_difficult") / "difficult.bed"
    path.write_text(BED)
    return str(path)


@pytest.fixture(scope="module")
def panel_bundle(tiny, bed, tmp_path_factory):
    """A panel bundle built through the CLI with the split on."""
    out = str(tmp_path_factory.mktemp("cli_bundle") / "b.json")
    assert main(["bundle", "build", "--panel", tiny["panel"], "--build", "sim", "--difficult", bed, "--out", out]) == 0
    return out


def _run(tiny, out, *extra):
    return main(
        [
            "run",
            tiny["modes"]["balanced"]["vcf"],
            "--build",
            "sim",
            "--ped",
            tiny["ped"],
            "--window",
            "200000",
            "--out",
            str(out),
            *extra,
        ]
    )


def test_regions_command_lists_every_region(capsys):
    assert main(["regions", "--build", "GRCh38"]) == 0
    lines = capsys.readouterr().out.strip().splitlines()
    rows = [line.split("\t") for line in lines[1:]]
    shipped = DifficultRegions.shipped(BUILDS["GRCh38"])
    assert [r[0] for r in rows] == [r.key for r in shipped.regions]
    by_key = {r[0]: r for r in rows}
    assert by_key["segdup"][1] == "segdup"
    assert float(by_key["segdup"][3]) == pytest.approx(153.7, abs=0.1)
    assert "17q21.31" in by_key["locus:17q21.31"][2]


def _table(out: str) -> dict[str, dict[str, str]]:
    lines = out.strip().splitlines()
    header = lines[0].split("\t")
    return {r.split("\t")[0]: dict(zip(header, r.split("\t"))) for r in lines[1:]}


def test_regions_with_targets_reports_their_share(tmp_path, capsys):
    shipped = DifficultRegions.shipped(BUILDS["GRCh38"])
    segdup = next(r for r in shipped.regions if r.key == "segdup")
    chrom, iv = next((c, v) for c, v in segdup.intervals.intervals.items() if len(v))
    start = int(iv[len(iv) // 2][0]) + 1000  # inside a segdup interval
    targets = tmp_path / "t.bed"
    # 1 Mb wholly inside PAR1 (chrX 10,001-2,781,479 on GRCh38), and a 5 kb target in a segdup.
    targets.write_text(f"chrX\t1000000\t2000000\nchr{chrom}\t{start}\t{start + 5000}\n")
    assert main(["regions", "--targets", str(targets), "--padding", "50"]) == 0
    rows = _table(capsys.readouterr().out)
    padded = Territory.from_bed(str(targets), 50, BUILDS["GRCh38"])
    expected = segdup.intervals.intersect(padded).total_bp() / 1e6
    assert expected >= 5100 / 1e6  # the 5 kb target plus 50 bp each side, and any segdup in the PAR target
    assert float(rows["segdup"]["target_mb"]) == pytest.approx(expected, abs=5e-4)
    assert float(rows["segdup"]["target_share"].rstrip("%")) == pytest.approx(
        100 * expected / (padded.total_bp() / 1e6), abs=0.1
    )
    assert float(rows["par"]["target_mb"]) == pytest.approx(1.0, abs=0.001)


def test_regions_prints_small_loci_with_three_decimals(tmp_path, capsys):
    bed = tmp_path / "d.bed"
    bed.write_text("chr1\t1000000\t1100000\tlocus\tTESTLOC\tTest locus\n")
    targets = tmp_path / "t.bed"
    targets.write_text("chr1\t1090000\t1200000\n")
    assert main(["regions", "--difficult", str(bed), "--targets", str(targets), "--padding", "50"]) == 0
    row = _table(capsys.readouterr().out)["locus:TESTLOC"]
    assert row["mb"] == "0.100"
    # 1,089,950 to 1,100,000 lies in the region: 10,050 bp of 110,100 padded.
    assert row["target_mb"] == "0.010"
    assert float(row["target_share"].rstrip("%")) == pytest.approx(100 * 10050 / 110100, abs=0.1)


def test_run_no_difficult_turns_the_split_off(tiny, bed, tmp_path, capsys):
    out = tmp_path / "off"
    with pytest.raises(SystemExit) as exc:
        _run(tiny, out, "--difficult", bed, "--no-difficult")
    assert "--no-difficult" in str(exc.value)
    assert _run(tiny, out, "--no-difficult") == 0
    report = json.load(open(os.path.join(out, "report.json")))
    assert report["difficult"] == {"status": "off: disabled by user"}
    assert "set aside: none (off: disabled by user)" in capsys.readouterr().out


def test_run_summary_lists_set_aside_mb_per_region(tiny, bed, panel_bundle, tmp_path, capsys):
    assert _run(tiny, tmp_path / "on", "--difficult", bed, "--bundle", panel_bundle) == 0
    lines = capsys.readouterr().out.splitlines()
    top = next(i for i, line in enumerate(lines) if line.startswith("  set aside:"))
    assert lines[top].startswith("  set aside: 0.300 Mb in difficult regions (")
    assert lines[top].endswith("% of the territory)")
    indented = []
    for line in lines[top + 1 :]:
        if not line.startswith("    "):
            break
        indented.append(line.strip())
    assert indented[0].startswith("segdup") and "0.200 Mb" in indented[0]
    assert indented[1].startswith("locus:TESTLOC") and "0.100 Mb" in indented[1]
    assert all("%" in line for line in indented)
    # Category order: segdup comes before locus, as CATEGORIES lists them.
    assert CATEGORIES.index("segdup") < CATEGORIES.index("locus")


def test_cli_panel_bundle_is_a_split_bundle_a_default_run_accepts(tiny, bed, panel_bundle, tmp_path):
    meta = json.load(open(panel_bundle))["meta"]
    assert meta["difficult"] is not None and meta["difficult"]["fingerprint"]
    assert _run(tiny, tmp_path / "r", "--difficult", bed, "--bundle", panel_bundle) == 0
    report = json.load(open(tmp_path / "r" / "report.json"))
    assert report["meta"]["difficult"]["status"] == "on"


def test_summary_counts_difficult_bases_on_x(tiny, tmp_path, capsys):
    bed = tmp_path / "x.bed"
    bed.write_text("chrX\t0\t100000\tsegdup\n")
    assert _run(tiny, tmp_path / "x", "--difficult", str(bed)) == 0
    out = capsys.readouterr().out
    report = json.load(open(tmp_path / "x" / "report.json"))
    assert report["meta"]["territory"]["difficult_x_mb"] == pytest.approx(0.1, abs=0.001)
    assert "set aside: 0.100 Mb in difficult regions" in out


@pytest.mark.parametrize(
    "flags, expect",
    [
        (["--difficult", "a.bed", "--difficult", "b.bed"], (["a.bed", "b.bed"], True)),
        (["--no-difficult"], (None, False)),
    ],
)
def test_bundle_gnomad_passes_difficult_and_split(monkeypatch, tmp_path, flags, expect):
    seen = {}

    class Stub:
        meta = {"contigs": ["1"], "missing_contigs": [], "territory_autosome_mb": 1.0, "has_total": True}
        def n_known(self):
            return 0

        def save(self, path):
            pass

    def fake(sites, **kwargs):
        seen.update(kwargs)
        return Stub()

    monkeypatch.setattr("vcq.api.gnomad_bundle", fake)
    assert main(["bundle", "gnomad", "--sites", "x.vcf.gz", "--out", str(tmp_path / "o"), *flags]) == 0
    assert (seen["difficult"], seen["split"]) == expect


def test_panel_bundle_built_with_chroms_keeps_the_whole_fingerprint(tiny, bed, tmp_path):
    out = str(tmp_path / "chr1.json")
    assert (
        main(
            [
                "bundle",
                "build",
                "--panel",
                tiny["panel"],
                "--build",
                "sim",
                "--difficult",
                bed,
                "--chroms",
                "chr1",
                "--out",
                out,
            ]
        )
        == 0
    )
    whole = DifficultRegions.from_beds([bed], BUILDS["sim"], with_par=False)
    meta = json.load(open(out))["meta"]
    assert meta["difficult"]["fingerprint"] == whole.bundle_fingerprint()
    # Only chr1's 0.2 Mb of the regions was set aside from 0.8 Mb.
    assert meta["autosome_mb"] == pytest.approx(0.6)
    assert meta["contigs"] == ["1"]
    # A whole-genome run covers chr2 and X, which the bundle's panel never saw.
    whole_dir = tmp_path / "whole"
    with pytest.warns(UserWarning, match="pooled density stands in"):
        assert _run(tiny, whole_dir, "--difficult", bed, "--bundle", out) == 0
    report = json.load(open(whole_dir / "report.json"))
    assert report["meta"]["difficult"]["status"] == "on"
    assert report["meta"]["bundle_unseen_contigs"] == ["2", "X"]
    # The same --chroms as the bundle: nothing unseen, no warning.
    chroms_dir = tmp_path / "chr1"
    with warnings.catch_warnings():
        warnings.filterwarnings("error", message=".*pooled density.*")
        assert _run(tiny, chroms_dir, "--difficult", bed, "--bundle", out, "--chroms", "chr1") == 0
    report = json.load(open(chroms_dir / "report.json"))
    assert report["meta"]["difficult"]["status"] == "on"
    assert report["meta"]["bundle_unseen_contigs"] == []


def _grch38_vcf(path, samples, seed):
    import numpy as np

    rng = np.random.default_rng(seed)
    lines = [
        "##fileformat=VCFv4.2",
        "##contig=<ID=chr22,length=50818468>",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples),
    ]
    for pos in range(16_000_000, 16_000_200, 2):
        gts = "\t".join(["0/0", "0/1", "1/1"][g] for g in rng.integers(0, 3, size=len(samples)))
        lines.append(f"chr22\t{pos}\t.\tA\tG\t.\tPASS\t.\tGT\t{gts}")
    path.write_text("\n".join(lines) + "\n")
    return str(path)


def test_cli_panel_bundle_with_shipped_grch38_regions(tmp_path):
    panel = _grch38_vcf(tmp_path / "panel.vcf", ["P1", "P2", "P3", "P4"], 1)
    cohort = _grch38_vcf(tmp_path / "cohort.vcf", ["S1", "S2", "S3"], 2)
    bundle = str(tmp_path / "b.json")
    assert main(["bundle", "build", "--panel", panel, "--chroms", "chr22", "--out", bundle]) == 0
    shipped = DifficultRegions.shipped(BUILDS["GRCh38"])
    meta = json.load(open(bundle))["meta"]
    assert meta["difficult"]["fingerprint"] == shipped.bundle_fingerprint()
    for extra in ([], ["--chroms", "chr22"]):
        out = tmp_path / ("run" + "".join(extra))
        assert main(["run", cohort, "--no-peddy", "--bundle", bundle, "--out", str(out), *extra]) == 0
        assert json.load(open(out / "report.json"))["meta"]["difficult"]["status"] == "on"


def test_exome_summary_set_aside_is_the_overlap_with_the_padded_targets(tiny, tmp_path, capsys):
    targets = tmp_path / "t.bed"
    targets.write_text("chr1\t100000\t300000\nchr2\t100000\t300000\nchrX\t400000\t500000\n")
    bed = tmp_path / "d.bed"
    bed.write_text("chr1\t250000\t400000\tsegdup\n")
    assert (
        _run(
            tiny,
            tmp_path / "ex",
            "--assay",
            "exome",
            "--targets",
            str(targets),
            "--padding",
            "50",
            "--difficult",
            str(bed),
        )
        == 0
    )
    genome = BUILDS["sim"]
    padded = Territory.from_bed(str(targets), 50, genome)
    overlap = DifficultRegions.from_beds([str(bed)], genome, with_par=False).union().intersect(padded).total_bp()
    assert overlap == 50_050
    mb, share = overlap / 1e6, 100 * overlap / padded.total_bp()
    out = capsys.readouterr().out
    assert f"set aside: {mb:.3f} Mb in difficult regions ({share:.1f}% of the territory)" in out
    line = next(x for x in out.splitlines() if x.startswith("    segdup"))
    assert f"{mb:.3f} Mb" in line and f"{share:.1f}%" in line
