"""Ancestry and relatedness end to end on real genotypes with planted relatives.

The cohort is drawn from peddy's 1000 Genomes panel (``simulate_reference_cohort``),
so vcq's KING-robust relatedness and the ancestry projection run for real. The report
tabs are then rendered in Node with the DOM stubbed (``tests/report_smoke.js``).
"""

from __future__ import annotations

import json
import os
import shutil
import subprocess

import pytest

import vcq
from vcq.config import SIMULATED
from vcq.scan.territory import Territory

_T1 = Territory.from_regions([("chr1", 1, 1_000_000)], SIMULATED)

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
    # Real genotypes of five super-populations: no sample reads as contaminated.
    assert result.pedigree_check["excess_het"] == []
    assert result.pedigree_check["excluded_trios"] == [] and all(s["founder"] for s in result.samples)


def test_a_false_trio_is_excluded_and_true_trios_kept(runs, reference_cohort):
    result, _ = runs["with_ped"]
    child, father, mother = reference_cohort["expected"]["contradicted_trio"]
    excluded = result.pedigree_check["excluded_trios"]
    assert [(t["child"], t["father"], t["mother"]) for t in excluded] == [(child, father, mother)]
    pairs = _pairs(result)
    assert not pairs[frozenset(("trio_child", "trio_sib"))]["contradicts"]  # listed siblings are siblings
    assert result.meta["n_trios"] == result.meta["n_trios_listed"] - 1


def test_spectrum_prunes_relatives_and_weights_a_gnomad_bundle_by_ancestry(reference_cohort, tmp_path):
    """No pedigree: relatives leave the spectrum; labels set the bundle's weights (decisions 0012, design)."""
    import numpy as np

    from vcq.expectations.gnomad import build_provider

    rng = np.random.default_rng(0)
    sites = []
    for _ in range(500):
        p = 10 ** rng.uniform(-3, -0.5, size=4)
        sites.append({g: (int(4000 * f), 8000, int(4000 * f * f)) for g, f in zip(("afr", "eas", "nfe", "sas"), p)})
    bundle = str(tmp_path / "gnomad.json")
    build_provider(sites, {"afr": 1, "eas": 1, "nfe": 1, "sas": 1}, territory=_T1).save(bundle)

    # About pruning and weights, not the split: the bundle sets no difficult regions aside.
    result = vcq.run(reference_cohort["vcf"], build="b37", bundle=bundle, label="gnomad", split=False)
    result.write(str(tmp_path / "gnomad_report"))
    if shutil.which("node"):
        done = subprocess.run(
            ["node", SMOKE, TEMPLATE, str(tmp_path / "gnomad_report" / "report.json")], capture_output=True, text=True
        )
        assert done.returncode == 0, done.stderr
    spectrum, expected = result.spectrum, reference_cohort["expected"]
    pruned = {p["sample"] for p in spectrum["pruned"]}
    # At least one of each close pair is gone, and no one outside those pairs.
    close = expected["duplicates"] + expected["parent_child"] + expected["siblings"]
    for a, b in close:
        assert {a, b} & pruned, (a, b)
    assert pruned <= {s for pair in close for s in pair}
    assert spectrum["status"] == "pruned" and spectrum["n_samples"] == result.meta["n_spectrum"]
    assert spectrum["n_samples"] == spectrum["n_founders"] - len(pruned)
    # Weights are the covered labels' shares of the spectrum set; AMR and UNKNOWN are counted out.
    covered = spectrum["covered"]
    assert set(covered) <= {"AFR", "EAS", "EUR", "SAS"} and spectrum["weights_source"] == "ancestry labels"
    total = sum(covered.values())
    for label, group in spectrum["label_to_group"].items():
        assert spectrum["weights"][group] == pytest.approx(covered[label] / total)
    assert sum(spectrum["not_covered"].values()) + total == spectrum["n_samples"]
    assert spectrum["stratum"] == "covered" and spectrum["strata"]["EUR"] >= 20
    # Each covered sample is compared with its own group's expected genotypes.
    rows = {r["sample"]: r for r in result.samples}
    for r in rows.values():
        group = spectrum["label_to_group"].get(r["ancestry"])
        assert r["expectation_group"] == group
        assert (r["expected_het_per_mb"] is None) == (group is None)


@pytest.mark.skipif(shutil.which("node") is None, reason="node is not installed")
def test_every_report_tab_renders(runs):
    reports = [path for _, path in runs.values()]
    for path in reports:
        assert json.load(open(path))["ancestry"]["status"] == "ok"
    done = subprocess.run(["node", SMOKE, TEMPLATE, *reports], capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
    assert done.stdout.startswith("ok:")
