"""Ancestry projection, ancestry-aware outlier flags, and relatedness without a pedigree."""

from __future__ import annotations

import os
import sys
import types

import numpy as np
import pysam
import pytest

import vcq
from vcq import api
from vcq.config import BUILDS
from vcq.scan import ancestry as anc
from vcq.scan import reader
from vcq.scan.sketch import Pedigree, apply_check, peddy_check


@pytest.fixture(scope="module")
def reference():
    ref = anc.load_reference("GRCh38")
    if ref is None:
        pytest.skip("peddy's reference panel is not installed")
    return ref


def test_reference_panel_loads_without_np_fromstring(reference):
    # peddy's own loader uses np.fromstring, removed for binary data in NumPy 2.
    assert reference.genotypes.shape == (2504, len(reference.sites))
    assert set(np.unique(reference.labels)) == set(range(len(anc.POPULATIONS)))


def test_projection_recovers_held_out_1000_genomes_labels(reference):
    rng = np.random.default_rng(1)
    test = rng.choice(2504, 300, replace=False)
    train = np.setdiff1d(np.arange(2504), test)
    panel = anc.Reference(reference.sites, reference.genotypes[train], reference.labels[train])
    found = np.ones(len(reference.sites), dtype=bool)
    result = anc.project([f"s{i}" for i in test], reference.genotypes[test], found, panel)
    truth = np.array([anc.POPULATIONS[label] for label in reference.labels[test]])
    assert result.status == "ok" and result.n_sites == len(reference.sites)
    assert (np.array(result.label) == truth).mean() >= 0.97
    assert result.pcs.shape == (300, 4)


def test_too_few_sites_is_a_skip_with_a_reason(reference):
    found = np.zeros(len(reference.sites), dtype=bool)
    found[: anc.MIN_SITES - 1] = True
    result = anc.project(["a"], np.zeros((1, anc.MIN_SITES - 1), np.int8), found, reference)
    assert result.status == "skipped" and "genome-wide" in result.reason
    assert result.to_dict()["samples"] == []


def _result(labels):
    n = len(labels)
    return anc.AncestryResult(
        status="ok",
        samples=tuple(f"s{i}" for i in range(n)),
        label=tuple(labels),
        probability=np.full(n, 0.9),
        pcs=np.zeros((n, 4)),
        n_sites=anc.MIN_SITES,
    )


def test_small_and_unknown_groups_fall_back_to_the_cohort():
    labels = ["AFR"] * 12 + ["EUR"] * 15 + ["EAS"] * 3 + [anc.UNKNOWN] * 2
    index, names = anc.groups(_result(labels), len(labels), min_size=10)
    assert names == ["cohort", "AFR", "EUR"]
    assert set(index[:12]) == {1} and set(index[12:27]) == {2} and set(index[27:]) == {0}
    assert anc.groups(None, 5, 10)[1] == ["cohort"]


def test_higher_african_heterozygosity_is_not_an_outlier_within_ancestry():
    rng = np.random.default_rng(0)
    eur = rng.normal(1000, 10, 40)
    afr = rng.normal(1200, 12, 20)  # ~20% more variants, as expected for African ancestry
    values = np.concatenate([eur, afr])
    pooled = api._robust_z(values)
    group, _ = anc.groups(_result(["EUR"] * 40 + ["AFR"] * 20), 60, 10)
    within = api._grouped_z(values, group)
    assert (np.abs(pooled[40:]) > 4).all()  # against the whole cohort every AFR sample is flagged
    assert not (np.abs(within) > 4).any()  # within ancestry none is
    values[45] = 1500  # a genuine outlier among the AFR samples is still caught
    assert abs(api._grouped_z(values, group)[45]) > 4


def test_run_reports_ancestry_groups_in_samples_and_chromosomes(tiny, monkeypatch):
    path = tiny["modes"]["balanced"]["vcf"]
    names = reader.sample_names(path)
    labels = ["AFR" if i % 2 else "EUR" for i in range(len(names))]
    fake = anc.AncestryResult(
        status="ok",
        samples=tuple(names),
        label=tuple(labels),
        probability=np.full(len(names), 0.99),
        pcs=np.zeros((len(names), 4)),
        n_sites=20000,
    )
    monkeypatch.setattr(api, "_ancestry", lambda *a, **k: fake)
    r = vcq.run(path, build="sim", window=200_000)
    assert r.ancestry["status"] == "ok" and r.ancestry["counts"] == {
        "AFR": labels.count("AFR"),
        "EUR": labels.count("EUR"),
    }
    assert {row["outlier_reference"] for row in r.samples} == {"AFR", "EUR"}
    assert r.samples[1]["ancestry"] == "AFR" and r.samples[1]["ancestry_probability"] == 0.99
    assert set(r.chromosomes["expected_by_group"]) == {"cohort", "AFR", "EUR"}
    assert "ancestry     AFR" in r.summary()


def test_run_on_a_non_human_build_skips_ancestry_with_a_reason(tiny):
    r = vcq.run(tiny["modes"]["balanced"]["vcf"], build="sim", window=200_000)
    assert r.ancestry["status"] == "skipped" and "GRCh37/GRCh38" in r.ancestry["reason"]
    assert {row["outlier_reference"] for row in r.samples} == {"cohort"}
    assert "ancestry     not estimated" in r.summary()


def test_no_peddy_turns_ancestry_off(tiny):
    r = vcq.run(tiny["modes"]["balanced"]["vcf"], build="sim", window=200_000, peddy=False)
    assert r.ancestry == {**r.ancestry, "status": "skipped", "reason": "disabled by user"}


def _pair(a, b, rel, duplicate=False):
    return {
        "sample_a": a,
        "sample_b": b,
        "rel": rel,
        "ibs0": 0,
        "ibs2": 900,
        "n": 20000,
        "pedigree_relatedness": 0.0,
        "pedigree_parents": False,
        "predicted_parents": False,
        "parent_error": False,
        "sample_duplication_error": duplicate,
    }


class _Frame:
    def __init__(self, rows):
        self.rows = rows

    def to_dict(self, orient):
        return self.rows


def test_relatedness_without_a_pedigree_reports_but_excludes_nothing(monkeypatch):
    calls = {}

    class Ped:
        def __init__(self, path):
            with open(path) as fh:
                calls["ped"] = fh.read().splitlines()

        def ped_check(self, vcf, sites, min_depth=5):
            calls["min_depth"] = min_depth
            return _Frame([_pair("a", "b", 0.51), _pair("a", "c", 0.98, duplicate=True), _pair("b", "c", 0.01)])

        def sex_check(self, vcf, pars):
            raise AssertionError("no pedigree, so no sex check")

    module = types.ModuleType("peddy")
    module.__file__ = "/site-packages/peddy/__init__.py"
    module.Ped = Ped
    monkeypatch.setitem(sys.modules, "peddy", module)

    check = peddy_check("x.vcf.gz", None, BUILDS["GRCh38"], samples=["a", "b", "c"], has_depth=False)
    assert calls["ped"] == ["a\ta\t0\t0\t0\t-9", "b\tb\t0\t0\t0\t-9", "c\tc\t0\t0\t0\t-9"]
    assert calls["min_depth"] == 0  # no FORMAT/DP: every depth reads as missing
    assert check.status == "ok" and len(check.contradicted_pairs) == 2
    reasons = sorted(check.contradicted_pairs.values())
    assert reasons[0].startswith("duplicate samples") and "unexpected parent-child (relatedness 0.51)" in reasons[1]

    ped = Pedigree.unrelated(["a", "b", "c"])
    cleaned, record = apply_check(ped, check)
    assert record == {"excluded_trios": [], "sex_reset": []}
    assert cleaned.founders.all()


def test_genotypes_at_matches_sites_with_or_without_chr_prefix(tmp_path):
    plain = tmp_path / "s.vcf"
    plain.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=1000>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n"
        "chr1\t100\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\t1/1\n"
        "chr1\t200\t.\tC\tT,G\t.\tPASS\t.\tGT\t0/1\t0/2\n"  # multi-allelic: never matched
        "chr1\t300\t.\tG\tA\t.\tPASS\t.\tGT\t./.\t0/0\n"
    )
    path = str(tmp_path / "s.vcf.gz")
    pysam.tabix_compress(str(plain), path, force=True)
    for indexed in (True, False):
        if indexed:
            pysam.tabix_index(path, preset="vcf", force=True)
        elif os.path.exists(path + ".tbi"):
            os.remove(path + ".tbi")
        found, gt = reader.genotypes_at(path, ["1:100:A:G", "1:200:C:T", "1:300:G:A", "1:300:G:C", "2:5:A:C"])
        assert found.tolist() == [True, False, True, False, False]
        assert gt.tolist() == [[1, 3], [2, 0]]  # samples x sites, 3 = missing
    assert reader.has_format(path, "GT") and not reader.has_format(path, "DP")


def test_negative_relatedness_is_not_kinship():
    """Unrelated people of different ancestries have negative relatedness; that is not a relative."""
    from vcq.scan.sketch import judge_pairs

    rows = judge_pairs([_pair("a", "b", -0.48), _pair("a", "c", 0.30), _pair("b", "c", 0.10)], pedigree_supplied=False)
    assert [r["contradicts"] for r in rows] == [False, True, False]


def test_pedigree_relatives_who_are_unrelated_are_still_contradictions():
    from vcq.scan.sketch import judge_pairs

    sibs = {**_pair("a", "b", 0.02), "pedigree_relatedness": 0.5}
    [row] = judge_pairs([sibs])
    assert row["contradicts"] and "pedigree expects 0.50" in row["reason"]


def test_a_single_chromosome_is_too_few_sites_to_judge_relatedness():
    from vcq.scan.sketch import MIN_PEDDY_SITES, judge_pairs

    [row] = judge_pairs([{**_pair("a", "b", 0.45), "n": 577}], pedigree_supplied=False)
    assert MIN_PEDDY_SITES > 577 and not row["informative"] and not row["contradicts"]


def test_siblings_are_not_called_parent_child():
    """Numbers from the reference-cohort fixture: siblings share some IBS0, parent and child none."""
    from vcq.scan.sketch import judge_pairs, relationship

    assert relationship(0.4943, 148, 23770) == "siblings"
    assert relationship(0.5004, 0, 23770) == "parent-child"
    assert relationship(1.0, 0, 23770) == "duplicate"
    assert relationship(0.25, 300, 23770) == "second-degree"
    assert relationship(-0.4, 900, 23770) == "unrelated"
    sibs = {**_pair("kid", "sib", 0.4943), "ibs0": 148, "n": 23770, "pedigree_relatedness": 0.5}
    [row] = judge_pairs([sibs])
    assert row["relationship"] == "siblings" and not row["contradicts"]


def test_reference_sample_ids_follow_the_panel_rows(reference):
    ids = anc.reference_sample_ids()
    assert len(ids) == len(set(ids)) == 2504 and ids[0] == "HG00096" and ids[-1] == "NA21144"
    # Spot checks of population against the panel's labels: GBR, PEL, JPT, YRI.
    for sample, population in (("HG00096", "EUR"), ("HG01938", "AMR"), ("NA19060", "EAS"), ("NA18486", "AFR")):
        assert anc.POPULATIONS[reference.labels[ids.index(sample)]] == population, sample
