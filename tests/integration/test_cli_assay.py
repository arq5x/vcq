"""``--assay``, ``--targets`` and ``--padding`` on the command line."""

from __future__ import annotations

import json
import os
import warnings

import pytest

from vcq.cli import main


@pytest.fixture(autouse=True)
def _quiet():
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message=".*outside the targets.*")
        yield


@pytest.fixture
def bed(tmp_path):
    path = tmp_path / "t.bed"
    path.write_text("chr1\t100000\t300000\nchr2\t100000\t300000\nchrX\t400000\t500000\n")
    return str(path)


def _common(tiny):
    return ["--build", "sim", "--ped", tiny["ped"], "--window", "200000"]


def test_cli_exome_run(tiny, bed, tmp_path, capsys):
    out = str(tmp_path / "out")
    code = main(["run", tiny["modes"]["balanced"]["vcf"], *_common(tiny), "--assay", "exome",
                 "--targets", bed, "--padding", "0", "--out", out])
    assert code == 0
    data = json.load(open(os.path.join(out, "report.json")))
    assert json.dumps(data).count('"assay": "exome"') >= 1
    assert "exome" in capsys.readouterr().out


def test_cli_exome_sketch_is_usage_error(tiny, bed, tmp_path):
    with pytest.raises(SystemExit) as exc:
        main(["run", tiny["modes"]["balanced"]["vcf"], *_common(tiny), "--assay", "exome",
              "--targets", bed, "--mode", "sketch", "--out", str(tmp_path / "o")])
    assert "--mode full" in str(exc.value)


def test_cli_bad_targets_is_usage_error(tiny, tmp_path):
    bad = tmp_path / "bad.bed"
    bad.write_text("chr1\tx\t10\n")
    with pytest.raises(SystemExit) as exc:
        main(["run", tiny["modes"]["balanced"]["vcf"], *_common(tiny), "--assay", "exome",
              "--targets", str(bad), "--out", str(tmp_path / "o")])
    msg = str(exc.value)
    assert str(bad) in msg and ":1" in msg


def test_cli_bundle_exome(tiny, bed, tmp_path):
    out = str(tmp_path / "b.json")
    main(["bundle", "build", "--panel", tiny["panel"], "--build", "sim", "--assay", "exome",
          "--targets", bed, "--padding", "0", "--out", out])
    meta = json.load(open(out))["meta"]
    assert meta["assay"] == "exome" and meta["territory_fingerprint"]
