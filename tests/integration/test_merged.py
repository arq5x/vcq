"""Merged input end to end: detection, override, bounds, and outputs."""

from __future__ import annotations

import json
import os

import pytest

import vcq
from vcq.cli import main
from vcq.scan import reader


@pytest.fixture(scope="module")
def joint(tiny, tiny_kwargs):
    return vcq.run(tiny["modes"]["balanced"]["vcf"], **tiny_kwargs)


@pytest.fixture(scope="module")
def merged(tiny, tiny_kwargs):
    return vcq.run(tiny["modes"]["balanced"]["merged_vcf"], **tiny_kwargs)


def test_simulated_merged_file_writes_non_carriers_as_missing(tiny):
    gts = [site.gt for site, _ in zip(reader.iter_sites(tiny["modes"]["balanced"]["merged_vcf"]), range(200))]
    assert all((g != 0).all() for g in gts)
    assert any((g == -1).any() for g in gts)


def test_joint_input_is_detected_as_joint(joint):
    assert joint.input["input_type"] == "joint" and joint.input["source"] == "auto"
    assert joint.meta["input_type"] == "joint"
    assert joint.score.views is None and joint.score.input_type == "joint"
    assert all(e.missing_as is None for e in joint.estimates)


def test_merged_input_is_detected_and_bounded(merged, joint):
    assert merged.input["input_type"] == "merged" and merged.input["source"] == "auto"
    assert merged.input["full_scan"]["unknown_fraction"] > 0.9
    readings = {e.missing_as for e in merged.estimates if e.estimator == "transmission"}
    assert "ref" in readings
    s = merged.score
    assert set(s.views) == {"ref", "unknown"}
    assert s.low <= s.value <= s.high
    assert s.low <= joint.score.low and s.high >= joint.score.high
    assert {"A": 0, "B": 1, "C": 2}[s.grade] > {"A": 0, "B": 1, "C": 2}[joint.score.grade]


def test_merged_estimates_that_do_not_depend_on_reference_calls_match_joint(merged, joint):
    """Read as hom-ref, a ./. merge of these calls is the joint callset."""
    for name in ("hemizygous", "allele_fraction", "titv", "controls"):
        a = next(e for e in joint.estimates if e.estimator == name)
        b = next(e for e in merged.estimates if e.estimator == name)
        assert a.value == pytest.approx(b.value), name


def test_override_reads_merged_input_as_joint(tiny, tiny_kwargs):
    r = vcq.run(tiny["modes"]["balanced"]["merged_vcf"], input_type="joint", **tiny_kwargs)
    assert r.input["input_type"] == "joint" and r.input["source"] == "override"
    assert r.input["detected"] == "merged"
    assert r.score is None or r.score.views is None


def test_cli_input_type_flag_and_json(tiny, tmp_path, capsys):
    out = str(tmp_path / "m")
    code = main(
        [
            "run",
            tiny["modes"]["balanced"]["merged_vcf"],
            "--build",
            "sim",
            "--ped",
            tiny["ped"],
            "--controls",
            tiny["controls"],
            "--window",
            "200000",
            "--input-type",
            "merged",
            "--out",
            out,
        ]
    )
    assert code == 0
    assert "merged input (override)" in capsys.readouterr().out
    saved = json.load(open(os.path.join(out, "report.json")))
    assert saved["schema_version"] == 6
    assert saved["input"]["input_type"] == "merged"
    assert saved["score"]["input_type"] == "merged" and set(saved["score"]["views"]) == {"ref", "unknown"}
    header = open(os.path.join(out, "estimates.tsv")).readline().rstrip("\n").split("\t")
    assert "missing_as" in header



def test_agreement_counts_each_estimator_once_on_merged_input(merged):
    """Both transmission readings are reported, but only the hom-ref one enters the fit."""
    for quantity, h in merged.fit["heterogeneity"].items():
        if not h:
            continue
        names = [i["estimator"] for i in h["influence"]]
        assert len(names) == len(set(names)), names
        expected = [e.estimator for e in merged.estimates
                    if e.quantity.value == quantity and e.missing_as != "unknown"]
        assert sorted(names) == sorted(expected)
