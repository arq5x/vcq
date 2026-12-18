"""``--difficult``, ``--no-difficult`` and ``vcq regions`` on the command line."""

from __future__ import annotations

import json
import os

import pytest

from vcq.cli import main
from vcq.config import BUILDS
from vcq.scan.difficult import CATEGORIES, DifficultRegions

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


def test_regions_with_targets_reports_their_share(tmp_path, capsys):
    targets = tmp_path / "t.bed"
    # 1 Mb wholly inside PAR1 (chrX 10,001-2,781,479 on GRCh38).
    targets.write_text("chrX\t1000000\t2000000\n")
    assert main(["regions", "--targets", str(targets), "--padding", "0"]) == 0
    lines = capsys.readouterr().out.strip().splitlines()
    header = lines[0].split("\t")
    rows = {r.split("\t")[0]: dict(zip(header, r.split("\t"))) for r in lines[1:]}
    par = rows["par"]
    assert float(par["target_mb"]) == pytest.approx(1.0, abs=0.05)
    assert float(par["target_share"].rstrip("%")) == pytest.approx(100.0, abs=0.5)
    assert float(rows["telomere"]["target_mb"]) == 0.0
    assert float(rows["segdup"]["target_mb"]) <= 1.0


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
    assert lines[top].startswith("  set aside: 0.3 Mb in difficult regions (")
    assert lines[top].endswith("% of the territory)")
    indented = []
    for line in lines[top + 1 :]:
        if not line.startswith("    "):
            break
        indented.append(line.strip())
    assert indented[0].startswith("segdup") and "0.2 Mb" in indented[0]
    assert indented[1].startswith("locus:TESTLOC") and "0.1 Mb" in indented[1]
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
    assert "set aside: 0.1 Mb in difficult regions" in out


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
        known = None

        def save(self, path):
            pass

    def fake(sites, **kwargs):
        seen.update(kwargs)
        return Stub()

    monkeypatch.setattr("vcq.api.gnomad_bundle", fake)
    assert main(["bundle", "gnomad", "--sites", "x.vcf.gz", "--out", str(tmp_path / "o.json"), *flags]) == 0
    assert (seen["difficult"], seen["split"]) == expect
