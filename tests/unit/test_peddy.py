"""Pedigree validation: the contradiction logic, with peddy's outputs mocked.

peddy's site lists are human-only, so the simulated data cannot exercise the
real library. These tests stand in a fake ``peddy`` module that returns rows
shaped like peddy's ``ped_check`` and ``sex_check`` DataFrames.
"""

from __future__ import annotations

import json
import os
import sys
import types

import numpy as np
import pytest

from vcq.config import BUILDS
from vcq.scan import sketch
from vcq.scan.sketch import (
    FEMALE,
    MALE,
    MIN_PEDDY_SITES,
    UNKNOWN_SEX,
    Pedigree,
    PedigreeCheck,
    apply_check,
    judge_pairs,
    judge_sex,
    peddy_check,
)

N = MIN_PEDDY_SITES * 10


def pair(a, b, rel, expected, parents=False, predicted=None, n=N, dup=False):
    """One peddy ``ped_check`` row, with numpy scalars as pandas would give."""
    predicted = parents if predicted is None else predicted
    return {
        "sample_a": a,
        "sample_b": b,
        "rel": np.float32(rel),
        "ibs0": np.int64(5),
        "ibs2": np.int64(900),
        "n": np.int64(n),
        "pedigree_relatedness": np.float32(expected),
        "pedigree_parents": np.bool_(parents),
        "predicted_parents": np.bool_(predicted),
        "parent_error": np.bool_(parents != predicted),
        "sample_duplication_error": np.bool_(dup),
        "rel_difference": np.float32(expected - rel),
    }


# ----------------------------------------------------------------- judging
def test_consistent_parent_child_is_not_a_contradiction():
    [row] = judge_pairs([pair("kid", "dad", 0.49, 0.5, parents=True)])
    assert row["informative"] and not row["contradicts"] and row["reason"] == ""


def test_listed_parent_that_is_not_a_parent_contradicts():
    [row] = judge_pairs([pair("kid", "dad", 0.02, 0.5, parents=True, predicted=False)])
    assert row["contradicts"]
    assert "genotypes say unrelated" in row["reason"] and "pedigree expects 0.50" in row["reason"]


def test_cryptic_parent_child_and_duplicates_contradict():
    cryptic, dup = judge_pairs(
        [
            pair("a", "b", 0.5, 0.0, parents=False, predicted=True),
            pair("c", "d", 0.98, 0.0, predicted=True, dup=True),
        ]
    )
    assert cryptic["contradicts"] and "not in pedigree" in cryptic["reason"]
    assert dup["contradicts"] and "duplicate samples" in dup["reason"]


def test_small_relatedness_gap_is_tolerated_large_is_not():
    near, far = judge_pairs([pair("a", "b", 0.15, 0.25), pair("a", "c", 0.0, 0.25)])
    assert not near["contradicts"]
    assert far["contradicts"] and "relatedness 0.00" in far["reason"]


def test_pairs_with_too_few_sites_are_not_judged():
    [row] = judge_pairs([pair("kid", "dad", 0.0, 0.5, parents=True, predicted=False, n=MIN_PEDDY_SITES - 1)])
    assert not row["informative"] and not row["contradicts"]


def test_rel_difference_is_derived_when_absent():
    row = pair("a", "b", 0.0, 0.5)
    del row["rel_difference"]
    [judged] = judge_pairs([row])
    assert judged["rel_difference"] == 0.5 and judged["contradicts"]


def test_judged_rows_are_plain_json():
    rows = judge_pairs([pair("a", "b", 0.5, 0.5, parents=True)])
    rows += judge_sex([{"sample_id": "a", "ped_sex": "male", "predicted_sex": "male", "het_ratio": np.float64(0.1)}])
    json.dumps(rows)


def test_sex_contradiction_needs_known_and_predicted_sex():
    rows = judge_sex(
        [
            {"sample_id": "m", "ped_sex": "male", "predicted_sex": "female", "het_ratio": 2.1},
            {"sample_id": "f", "ped_sex": "female", "predicted_sex": "female", "het_ratio": 2.0},
            {"sample_id": "u", "ped_sex": "unknown", "predicted_sex": "male", "het_ratio": 0.1},
            {"sample_id": "x", "ped_sex": "male", "predicted_sex": "UNKNOWN", "het_ratio": -0.06},
        ]
    )
    assert [r["contradicts"] for r in rows] == [True, False, False, False]
    assert rows[0]["predicted_sex"] == "female" and rows[3]["predicted_sex"] == "unknown"


# ------------------------------------------------------------ applying it
@pytest.fixture
def family():
    # Two trios: kid1 (dad1, mom1) and kid2 (dad2, mom2).
    samples = ["dad1", "mom1", "kid1", "dad2", "mom2", "kid2"]
    return Pedigree(
        samples=tuple(samples),
        founders=np.array([1, 1, 0, 1, 1, 0], dtype=bool),
        trios=np.array([[2, 0, 1], [5, 3, 4]], dtype=np.int64),
        sex=np.array([MALE, FEMALE, MALE, MALE, FEMALE, FEMALE], dtype=np.int8),
    )


def test_trio_with_a_contradicted_parent_is_excluded(family):
    check = PedigreeCheck(
        status="ok",
        pairs=tuple(
            judge_pairs(
                [
                    pair("kid1", "dad1", 0.5, 0.5, parents=True),
                    pair("mom1", "kid1", 0.5, 0.5, parents=True),
                    pair("dad2", "kid2", 0.01, 0.5, parents=True, predicted=False),  # order of a/b does not matter
                    pair("kid2", "mom2", 0.5, 0.5, parents=True),
                ]
            )
        ),
    )
    cleaned, record = apply_check(family, check)
    assert cleaned.trios.tolist() == [[2, 0, 1]]
    [excluded] = record["excluded_trios"]
    assert (excluded["child"], excluded["father"], excluded["mother"]) == ("kid2", "dad2", "mom2")
    assert excluded["reason"].startswith("kid2-dad2:")
    # Founders are untouched; only the trio list changes.
    assert np.array_equal(cleaned.founders, family.founders)


def test_contradiction_outside_trios_excludes_nothing(family):
    check = PedigreeCheck(status="ok", pairs=tuple(judge_pairs([pair("dad1", "dad2", 0.5, 0.0, predicted=True)])))
    cleaned, record = apply_check(family, check)
    assert np.array_equal(cleaned.trios, family.trios) and record["excluded_trios"] == []


def test_sex_mismatch_is_reset_to_unknown(family):
    check = PedigreeCheck(
        status="ok",
        sex=tuple(
            judge_sex(
                [
                    {"sample_id": "kid1", "ped_sex": "male", "predicted_sex": "female", "het_ratio": 2.0},
                ]
            )
        ),
    )
    cleaned, record = apply_check(family, check)
    assert record["sex_reset"] == ["kid1"]
    assert cleaned.sex[2] == UNKNOWN_SEX and cleaned.sex[0] == MALE
    assert family.sex[2] == MALE  # the input pedigree is not mutated


def test_skipped_check_changes_nothing(family):
    cleaned, record = apply_check(family, PedigreeCheck.skipped("no peddy"))
    assert cleaned is family and record == {"excluded_trios": [], "sex_reset": []}


# -------------------------------------------------- peddy_check with a fake
class _Frame:
    """Just enough of a DataFrame: ``to_dict("records")``."""

    def __init__(self, rows):
        self.rows = rows

    def to_dict(self, orient):
        assert orient == "records"
        return self.rows


def fake_peddy(monkeypatch, pairs, sex=(), sex_error=None, pairs_error=None):
    """Install a fake ``peddy`` module; returns the calls it received."""
    calls = {}

    class Ped:
        def __init__(self, path):
            calls["ped"] = path
            with open(path) if os.path.exists(path) else open(os.devnull) as fh:
                calls["ped_lines"] = fh.read().splitlines()

        def ped_check(self, vcf, sites, min_depth=5):
            calls["sites"] = sites
            calls["min_depth"] = min_depth
            if pairs_error:
                raise pairs_error
            return _Frame(list(pairs))

        def sex_check(self, vcf, pars):
            calls["pars"] = pars
            if sex_error:
                raise sex_error
            return _Frame(list(sex))

    module = types.ModuleType("peddy")
    module.__file__ = "/site-packages/peddy/__init__.py"
    module.Ped = Ped
    monkeypatch.setitem(sys.modules, "peddy", module)
    return calls


def test_peddy_check_runs_and_trims_pairs(monkeypatch):
    calls = fake_peddy(
        monkeypatch,
        pairs=[
            pair("kid", "dad", 0.5, 0.5, parents=True),
            pair("kid", "stranger", 0.0, 0.0),
            pair("dad", "stranger", 0.5, 0.0, predicted=True),
        ],
        sex=[{"sample_id": "kid", "ped_sex": "male", "predicted_sex": "female", "het_ratio": 2.0}],
    )
    check = peddy_check("x.vcf.gz", "x.ped", BUILDS["GRCh38"])
    assert check.status == "ok" and check.n_pairs == 3
    # The unrelated, consistent pair is dropped from the record.
    assert [(p["sample_a"], p["sample_b"]) for p in check.pairs] == [("kid", "dad"), ("dad", "stranger")]
    assert check.contradicted_pairs.keys() == {frozenset(("dad", "stranger"))}
    assert check.sex_errors == {"kid"}
    assert calls["sites"] == "/site-packages/peddy/GRCH38.sites"
    assert calls["pars"] == ("X:10001-2781479", "X:155701383-156030895")
    summary = check.to_dict()
    assert summary["n_contradicted_pairs"] == 1 and summary["n_sex_errors"] == 1
    json.dumps(summary)


def test_grch37_uses_the_grch37_site_list(monkeypatch):
    calls = fake_peddy(monkeypatch, pairs=[pair("a", "b", 0.5, 0.5, parents=True)])
    peddy_check("x.vcf.gz", "x.ped", BUILDS["b37"])
    assert calls["sites"].endswith("GRCH37.sites") and calls["pars"][0].startswith("X:60001")


def test_peddy_failure_is_a_skip_not_an_error(monkeypatch):
    fake_peddy(monkeypatch, pairs=[], pairs_error=ValueError("sample not in VCF"))
    check = peddy_check("x.vcf.gz", "x.ped", BUILDS["GRCh38"])
    assert check.status == "skipped" and "sample not in VCF" in check.reason


def test_too_few_sites_is_a_skip(monkeypatch):
    fake_peddy(monkeypatch, pairs=[pair("a", "b", 0.0, 0.5, parents=True, predicted=False, n=10)])
    check = peddy_check("x.vcf.gz", "x.ped", BUILDS["GRCh38"])
    assert check.status == "skipped" and "too few" in check.reason


def test_sex_check_failure_is_a_note(monkeypatch):
    fake_peddy(monkeypatch, pairs=[pair("a", "b", 0.5, 0.5, parents=True)], sex_error=StopIteration())
    check = peddy_check("x.vcf.gz", "x.ped", BUILDS["GRCh38"])
    assert check.status == "ok" and check.sex == () and "sex check failed" in check.notes[0]


def test_non_human_build_skips_without_importing_peddy(monkeypatch):
    calls = fake_peddy(monkeypatch, pairs=[])
    check = peddy_check("x.vcf.gz", "x.ped", BUILDS["sim"])
    assert check.status == "skipped" and "'sim'" in check.reason and calls == {}


def test_missing_peddy_degrades_cleanly(monkeypatch):
    monkeypatch.setitem(sys.modules, "peddy", None)  # makes ``import peddy`` raise ImportError
    check = peddy_check("x.vcf.gz", "x.ped", BUILDS["GRCh38"])
    assert check.status == "skipped" and "not installed" in check.reason
    assert check.to_dict()["pairs"] == []


# ---------------------------------------------------- through vcq.run
def test_run_excludes_contradicted_trio(tiny, tiny_kwargs, monkeypatch):
    """With a fake peddy, a contradicted trio never reaches the transmission counters."""
    import vcq

    vcf = tiny["modes"]["balanced"]["vcf"]
    samples = vcq.api.reader.sample_names(vcf)
    ped = Pedigree.from_ped(tiny["ped"], samples)
    child, father, _mother = (samples[i] for i in ped.trios[0])
    fake_peddy(monkeypatch, pairs=[pair(child, father, 0.0, 0.5, parents=True, predicted=False)])
    monkeypatch.setitem(sketch.PEDDY_SITES, "sim", "GRCH38.sites")

    result = vcq.run(vcf, **tiny_kwargs)
    check = result.pedigree_check
    assert check["status"] == "ok" and [t["child"] for t in check["excluded_trios"]] == [child]
    assert result.meta["n_trios"] == result.meta["n_trios_listed"] - 1 == len(ped.trios) - 1
    transmission = next(e for e in result.estimates if e.estimator == "transmission")
    assert len(transmission.details["per_trio_common"]) == len(ped.trios) - 1
    assert "1 trios excluded" in result.summary()


def test_run_prunes_close_relatives_from_the_spectrum_only(tiny, tiny_kwargs, monkeypatch):
    """A duplicate and a sibling pair among founders leave carrier_hist, and nothing else (decision 0012)."""
    import vcq

    vcf = tiny["modes"]["balanced"]["vcf"]
    fake_peddy(monkeypatch, pairs=[pair("U000", "U001", 0.99, 0.0), pair("U002", "U003", 0.5, 0.0)])
    monkeypatch.setitem(sketch.PEDDY_SITES, "sim", "GRCH38.sites")
    result = vcq.run(vcf, **tiny_kwargs)
    baseline = vcq.run(vcf, **{**tiny_kwargs, "peddy": False})

    spectrum = result.spectrum
    assert spectrum["status"] == "pruned" and len(spectrum["pruned"]) == 2
    assert {p["sample"] for p in spectrum["pruned"]} <= {"U000", "U001", "U002", "U003"}
    assert result.meta["n_spectrum"] == result.meta["n_founders"] - 2
    assert baseline.spectrum["status"] == "not pruned" and "disabled by user" in baseline.spectrum["reason"]
    assert baseline.meta["n_spectrum"] == baseline.meta["n_founders"]
    # Founders, singletons and the per-sample table are unchanged.
    assert result.meta["n_founders"] == baseline.meta["n_founders"]
    assert result.samples == baseline.samples
    for name in ("titv", "allele_fraction", "transmission"):
        a = next(e for e in result.estimates if e.estimator == name)
        b = next(e for e in baseline.estimates if e.estimator == name)
        assert a.value == b.value, name


def test_run_with_peddy_missing_records_the_skip(tiny, tiny_kwargs, monkeypatch):
    import vcq

    monkeypatch.setitem(sys.modules, "peddy", None)
    monkeypatch.setitem(sketch.PEDDY_SITES, "sim", "GRCH38.sites")
    result = vcq.run(tiny["modes"]["balanced"]["vcf"], **tiny_kwargs)
    assert result.pedigree_check["status"] == "skipped" and "not installed" in result.pedigree_check["reason"]
    assert result.meta["n_trios"] == result.meta["n_trios_listed"] > 0
    assert "transmission" in {e.estimator for e in result.estimates}
    assert "not checked: peddy is not installed" in result.summary()


# ------------------------------------------------------ turning it off
def test_cli_no_peddy_flag_parses():
    from vcq.cli import build_parser

    parser = build_parser()
    assert parser.parse_args(["run", "x.vcf.gz", "--out", "o"]).peddy is True
    assert parser.parse_args(["run", "x.vcf.gz", "--out", "o", "--no-peddy"]).peddy is False
    assert parser.parse_args(["compare", "a.vcf", "b.vcf", "--out", "o", "--no-peddy"]).peddy is False


def test_run_with_peddy_disabled_records_skip_and_never_calls_peddy(tiny, tiny_kwargs, monkeypatch):
    import vcq

    def boom(*args, **kwargs):
        raise AssertionError("peddy_check must not be called when disabled")

    monkeypatch.setattr(vcq.api, "peddy_check", boom)
    monkeypatch.setitem(sketch.PEDDY_SITES, "sim", "GRCH38.sites")
    result = vcq.run(tiny["modes"]["balanced"]["vcf"], peddy=False, **tiny_kwargs)
    check = result.pedigree_check
    assert check["status"] == "skipped" and check["reason"] == "disabled by user"
    assert result.meta["n_trios"] == result.meta["n_trios_listed"] > 0
    assert "not checked: disabled by user" in result.summary()


def test_cli_no_peddy_reaches_run(tiny, tmp_path, monkeypatch, capsys):
    import vcq.api
    from vcq.cli import main

    seen = {}
    real_run = vcq.api.run

    def spy(*args, **kwargs):
        seen["peddy"] = kwargs.get("peddy")
        return real_run(*args, **kwargs)

    monkeypatch.setattr(vcq.api, "run", spy)
    code = main(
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
            str(tmp_path),
            "--no-peddy",
        ]
    )
    assert code == 0 and seen["peddy"] is False
    assert "disabled by user" in capsys.readouterr().out
