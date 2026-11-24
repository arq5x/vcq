"""Ancestry and relatedness end to end on real genotypes with planted relatives.

The cohort is drawn from peddy's 1000 Genomes panel (``simulate_reference_cohort``),
so peddy's relatedness and the ancestry projection run for real. The report
tabs are then rendered in Node with the DOM stubbed (``tests/report_smoke.js``).
"""

from __future__ import annotations

import json
import os
import shutil
import subprocess

import pytest

import vcq

SMOKE = os.path.join(os.path.dirname(__file__), "..", "report_smoke.js")
TEMPLATE = os.path.join(os.path.dirname(vcq.__file__), "report", "template.html")


@pytest.fixture(scope="module")
def runs(reference_cohort, tmp_path_factory):
    out = {}
    for label, ped in (("no_ped", None), ("with_ped", reference_cohort["ped"])):
        result = vcq.run(reference_cohort["vcf"], build="b37", pedigree=ped, label=label)
        path = tmp_path_factory.mktemp(label)
        result.write(str(path))
        out[label] = (result, str(path / "report.json"))
    return out


def _pairs(result):
    return {frozenset((p["sample_a"], p["sample_b"])): p for p in result.pedigree_check["pairs"]}


def test_ancestry_labels_the_unadmixed_populations(runs, reference_cohort):
    result, _ = runs["no_ped"]
    expected = reference_cohort["expected"]["ancestry"]
    assert result.ancestry["status"] == "ok" and result.ancestry["n_sites"] > 20000
    labels = {s["sample"]: s["ancestry"] for s in result.samples}
    for pop in ("AFR", "EAS", "EUR", "SAS"):  # AMR is admixed and may read as EUR
        members = [n for n, p in expected.items() if p == pop]
        assert sum(labels[n] == pop for n in members) >= len(members) - 1, pop
    [(_, duplicate)] = reference_cohort["expected"]["duplicates"]
    assert labels[duplicate] == "AFR" and labels["false_child"] == "EAS"
    # Founders carry real 1000 Genomes IDs, which do not name their population.
    assert all(n.startswith(("HG", "NA")) for n in expected)


def test_relatives_are_found_and_named_without_a_pedigree(runs, reference_cohort):
    result, _ = runs["no_ped"]
    pairs, expected = _pairs(result), reference_cohort["expected"]
    for a, b in expected["duplicates"]:
        assert pairs[frozenset((a, b))]["relationship"] == "duplicate"
    for a, b in expected["parent_child"]:
        assert pairs[frozenset((a, b))]["relationship"] == "parent-child", (a, b)
    for a, b in expected["siblings"]:
        assert pairs[frozenset((a, b))]["relationship"] == "siblings"
    flagged = {k for k, p in pairs.items() if p["contradicts"]}
    planted = {frozenset(x) for x in expected["duplicates"] + expected["parent_child"] + expected["siblings"]}
    assert flagged == planted  # nothing else in 125 people is called related
    assert result.pedigree_check["excluded_trios"] == [] and all(s["founder"] for s in result.samples)


def test_a_false_trio_is_excluded_and_true_trios_kept(runs, reference_cohort):
    result, _ = runs["with_ped"]
    child, father, mother = reference_cohort["expected"]["contradicted_trio"]
    excluded = result.pedigree_check["excluded_trios"]
    assert [(t["child"], t["father"], t["mother"]) for t in excluded] == [(child, father, mother)]
    pairs = _pairs(result)
    assert not pairs[frozenset(("trio_child", "trio_sib"))]["contradicts"]  # listed siblings are siblings
    assert result.meta["n_trios"] == result.meta["n_trios_listed"] - 1


@pytest.mark.skipif(shutil.which("node") is None, reason="node is not installed")
def test_every_report_tab_renders(runs):
    reports = [path for _, path in runs.values()]
    for path in reports:
        assert json.load(open(path))["ancestry"]["status"] == "ok"
    done = subprocess.run(["node", SMOKE, TEMPLATE, *reports], capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
    assert done.stdout.startswith("ok:")
