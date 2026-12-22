"""Sample groups: reading the file, and results for the cohort and each group (vcq.groups)."""

from __future__ import annotations

import csv
import os
import subprocess

import numpy as np
import pytest

from vcq.groups import flat_rows, read_groups
from vcq.scan.counters import SPECTRUM_CLASSES


def _write(path, text):
    path.write_text(text)
    return str(path)


def test_read_groups_keeps_assigned_values_and_reports_strangers(tmp_path):
    path = _write(
        tmp_path / "g.tsv",
        "## made by hand\n#Sample\tcenter\tgeneration\tempty\n"
        "a\tWashU\t1\t\nb\tCIDR\tNA\t.\nzz\tCIDR\t2\t\nc\t\t3\tn/a\n",
    )
    g = read_groups(path, ["a", "b", "c", "d"])
    assert g.columns == ("center", "generation")  # a column with no assigned value is dropped
    assert g.labels["center"].tolist() == ["WashU", "CIDR", "", ""]
    assert g.labels["generation"].tolist() == ["1", "", "3", ""]
    assert g.n_listed == 4 and g.not_in_vcf == ("zz",)


@pytest.mark.parametrize(
    "text, says",
    [
        ("name\tcenter\na\tx\n", "'sample' column"),
        ("sample\na\n", "no grouping column"),
        ("sample\tcenter\na\tx\na\ty\n", "listed twice"),
        ("", "empty"),
    ],
)
def test_read_groups_rejects_unusable_files(tmp_path, text, says):
    with pytest.raises(ValueError, match=says):
        read_groups(_write(tmp_path / "g.tsv", text), ["a"])


@pytest.fixture(scope="module")
def grouped(tiny, tiny_kwargs, tmp_path_factory):
    import vcq

    vcf = tiny["modes"]["balanced"]["vcf"]
    from vcq.scan.reader import sample_names

    samples = sample_names(vcf)
    out = tmp_path_factory.mktemp("groups")
    path = out / "groups.tsv"
    with open(path, "w") as handle:
        handle.write("sample\thalf\tthird\n")
        for i, s in enumerate(samples):
            handle.write(f"{s}\t{'first' if i < len(samples) // 2 else 'second'}\t{'NA' if i % 3 == 0 else i % 3}\n")
    result = vcq.run(vcf, **tiny_kwargs, groups=str(path))
    result.write(str(out / "run"))
    return result, samples, out


def test_cohort_row_repeats_the_run_and_groups_partition_it(grouped):
    result, samples, _ = grouped
    section = result.groups
    assert section["status"] == "on" and section["classes"] == list(SPECTRUM_CLASSES)
    cohort = section["cohort"]
    assert cohort["n_samples"] == len(samples) and cohort["n_unrelated"] == result.meta["n_spectrum"]
    for name in ("allele_fraction", "titv", "transmission"):
        e = next(
            (
                e
                for e in result.estimates
                if e.estimator == name and e.quantity.value == "fp_per_mb" and e.missing_as in (None, "ref")
            ),
            None,
        )
        if e is not None:
            assert cohort[name]["value"] == pytest.approx(e.value)
    half = next(c for c in section["columns"] if c["name"] == "half")
    assert sum(g["n_samples"] for g in half["groups"]) == len(samples) and half["n_unassigned"] == 0
    assert sum(g["n_calls"] for g in half["groups"]) == cohort["n_calls"]
    assert sum(g["n_singletons"] for g in half["groups"]) == cohort["n_singletons"]
    assert half["labels"] == ["first" if i < len(samples) // 2 else "second" for i in range(len(samples))]
    metrics = {t["metric"] for t in half["tests"]}
    assert {"nonref_per_mb", "singletons_per_mb", "singletons:C>T", "calls:T>C"} <= metrics
    for t in half["tests"]:
        assert 0 <= t["p"] <= 1 and t["q"] >= t["p"] - 1e-12 and t["significant"] == (t["q"] < 0.05)
        assert {g["group"] for g in t["groups"]} <= {"first", "second"}
    for g in half["groups"] + [cohort]:
        if g["spectrum_singletons"]:
            assert all(
                lo <= v <= hi
                for lo, v, hi in zip(
                    g["spectrum_singletons_low"], g["spectrum_singletons"], g["spectrum_singletons_high"]
                )
            )
    third = next(c for c in section["columns"] if c["name"] == "third")
    assert third["n_unassigned"] == len(range(0, len(samples), 3))
    for g in half["groups"] + [cohort]:
        assert sum(g["spectrum_calls"]) == pytest.approx(1.0, abs=1e-3)
        assert [r["class"] for r in g["transmission_by_class"]] == list(SPECTRUM_CLASSES)


def test_groups_tsv_and_report_render(grouped):
    result, _, out = grouped
    rows = list(csv.DictReader(open(out / "run" / "groups.tsv"), delimiter="\t"))
    assert rows[0]["column"] == "cohort" and {r["column"] for r in rows} == {"cohort", "half", "third"}
    tests = list(csv.DictReader(open(out / "run" / "group_tests.tsv"), delimiter="\t"))
    assert tests and {r["column"] for r in tests} == {"half", "third"}
    assert result.to_dict()["meta"]["groups"].endswith("groups.tsv")
    root = os.path.dirname(os.path.dirname(__file__))
    template = os.path.join(os.path.dirname(root), "src", "vcq", "report", "template.html")
    for script in ("report_smoke.js", "report_docs.js", "report_export.js"):
        done = subprocess.run(
            ["node", os.path.join(root, script), template, str(out / "run" / "report.json")],
            capture_output=True,
            text=True,
        )
        assert done.returncode == 0, done.stderr


def test_without_a_groups_file_the_cohort_row_is_still_there(tiny, tiny_kwargs):
    import vcq

    result = vcq.run(tiny["modes"]["balanced"]["vcf"], **tiny_kwargs, mode="quick", windows=4)
    assert result.groups["status"] == "off" and result.groups["cohort"]["n_samples"] > 0
    assert flat_rows(result.groups)[0]["group"] == "cohort"
    assert np.isclose(sum(result.groups["cohort"]["spectrum_calls"]), 1.0, atol=1e-3)
