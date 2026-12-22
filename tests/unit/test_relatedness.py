"""Relatedness and pedigree validation: KING-robust pairs, pedigree kinship, sex, and the run wiring.

The reference sites are human-only, so the simulated build cannot reach the
real read; run-level tests stand in the shared read of the reference sites
(``api._relatedness_and_ancestry``). Relatedness itself is tested on
synthetic genotypes here and on real 1000 Genomes genotypes with planted
relatives in tests/integration/test_reference_cohort.py.
"""

from __future__ import annotations

import json

import numpy as np
import pytest

from vcq.scan import ancestry as anc
from vcq.scan.kinship import pair_counts, pedigree_relations
from vcq.scan.sketch import (
    EXCESS_HET_RATIO,
    EXCESS_MEDIAN_REL,
    FEMALE,
    MALE,
    MIN_RELATEDNESS_SITES,
    REL_TOLERANCE,
    UNKNOWN_SEX,
    Pedigree,
    PedigreeCheck,
    apply_check,
    het_ratio,
    judge_pairs,
    median_relatedness,
    relatedness_check,
    reset_contradicted_sex,
    sex_check,
)

N = MIN_RELATEDNESS_SITES * 10


def pair(a, b, rel, expected, parents=False, n=N, ibs0=0):
    """One pair row as :func:`relatedness_check` builds it."""
    return {
        "sample_a": a,
        "sample_b": b,
        "rel": rel,
        "ibs0": ibs0,
        "ibs2": 900,
        "n": n,
        "pedigree_relatedness": expected,
        "pedigree_parents": parents,
    }


# ----------------------------------------------------------------- judging
def test_consistent_parent_child_is_not_a_contradiction():
    [row] = judge_pairs([pair("kid", "dad", 0.49, 0.5, parents=True)])
    assert row["informative"] and not row["contradicts"] and row["reason"] == ""


def test_listed_parent_that_is_not_a_parent_contradicts():
    [row] = judge_pairs([pair("kid", "dad", 0.02, 0.5, parents=True, ibs0=900)])
    assert row["contradicts"]
    assert "genotypes say unrelated" in row["reason"] and "pedigree expects 0.50" in row["reason"]


def test_cryptic_parent_child_and_duplicates_contradict():
    cryptic, dup = judge_pairs([pair("a", "b", 0.5, 0.0), pair("c", "d", 0.98, 0.0)])
    assert cryptic["contradicts"] and "not in pedigree" in cryptic["reason"]
    assert dup["contradicts"] and "duplicate samples" in dup["reason"]


def test_small_relatedness_gap_is_tolerated_large_is_not():
    near, far = judge_pairs([pair("a", "b", 0.15, 0.25, ibs0=500), pair("a", "c", 0.0, 0.25, ibs0=900)])
    assert not near["contradicts"]
    assert far["contradicts"] and "relatedness 0.00" in far["reason"]


def test_pairs_with_too_few_sites_are_not_judged():
    [row] = judge_pairs([pair("kid", "dad", 0.0, 0.5, parents=True, n=MIN_RELATEDNESS_SITES - 1)])
    assert not row["informative"] and not row["contradicts"]


def test_judged_rows_are_plain_json():
    rows = judge_pairs([pair("a", "b", 0.5, 0.5, parents=True)])
    rows += sex_check(["a"], np.array([MALE]), np.array([1]), np.array([60]))
    json.dumps(rows)


# --------------------------------------------------------------------- sex
def test_sex_comes_from_x_heterozygosity_and_needs_a_known_pedigree_sex():
    rows = sex_check(
        ["m_as_f", "f", "u", "few"],
        np.array([FEMALE, FEMALE, UNKNOWN_SEX, MALE]),
        x_het=np.array([2, 40, 3, 1]),
        x_homalt=np.array([98, 60, 97, 5]),
    )
    assert [r["predicted_sex"] for r in rows] == ["male", "female", "male", "unknown"]
    assert [r["contradicts"] for r in rows] == [True, False, False, False]
    assert rows[0]["het_ratio"] == pytest.approx(2 / 98, abs=1e-4)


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
                    pair("dad2", "kid2", 0.01, 0.5, parents=True, ibs0=900),  # order of a/b does not matter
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
    assert np.array_equal(cleaned.founders, family.founders)


def test_trio_with_a_parent_too_thin_to_check_is_excluded(family):
    # A sample with few confident genotypes (a failed library) leaves too few
    # usable sites to judge its pairs; its trios would read as over-transmitting.
    check = PedigreeCheck(
        status="ok",
        pairs=tuple(
            judge_pairs(
                [
                    pair("kid1", "dad1", 0.5, 0.5, parents=True),
                    pair("mom1", "kid1", 0.5, 0.5, parents=True),
                    pair("dad2", "kid2", -0.4, 0.5, parents=True, n=609),
                    pair("kid2", "mom2", 0.5, 0.5, parents=True),
                    pair("dad2", "dad1", -0.3, 0.0, n=609),  # thin, but not a parent-child pair
                ]
            )
        ),
    )
    thin = [p for p in check.pairs if not p["informative"]]
    assert all(p["relationship"] == "not judged" and not p["contradicts"] for p in thin)
    assert thin[0]["reason"] == "not judged: 609 usable sites, 5,000 needed"
    cleaned, record = apply_check(family, check)
    assert cleaned.trios.tolist() == [[2, 0, 1]]
    [excluded] = record["excluded_trios"]
    assert excluded["child"] == "kid2"
    assert excluded["reason"] == "kid2-dad2: not judged: 609 usable sites, 5,000 needed"
    assert check.contradicted_pairs == {}


def test_contradiction_outside_trios_excludes_nothing(family):
    check = PedigreeCheck(status="ok", pairs=tuple(judge_pairs([pair("dad1", "dad2", 0.5, 0.0)])))
    cleaned, record = apply_check(family, check)
    assert np.array_equal(cleaned.trios, family.trios) and record["excluded_trios"] == []


def test_sex_mismatch_is_reset_to_unknown(family):
    rows = sex_check(family.samples, family.sex, x_het=np.array([0, 40, 40, 0, 40, 40]), x_homalt=np.full(6, 60))
    cleaned, reset = reset_contradicted_sex(family, PedigreeCheck(status="ok", sex=tuple(rows)))
    assert reset == ["kid1"]  # listed male, X says female
    assert cleaned.sex[2] == UNKNOWN_SEX and cleaned.sex[0] == MALE
    assert family.sex[2] == MALE  # the input pedigree is not mutated


def test_skipped_check_changes_nothing(family):
    cleaned, record = apply_check(family, PedigreeCheck.skipped("no reference"))
    assert cleaned is family and record == {"excluded_trios": [], "sex_reset": []}


# --------------------------------------------------- KING on genotypes
def cohort(m=20_000, seed=0):
    """Genotypes of dad, mom, two children, a stranger, and a duplicate of the stranger."""
    rng = np.random.default_rng(seed)
    p = rng.uniform(0.05, 0.5, m)

    def person():
        return [(rng.random(m) < p).astype(np.int8) for _ in range(2)]

    def child(dad, mom):
        return [np.where(rng.random(m) < 0.5, *parent) for parent in (dad, mom)]

    dad, mom, stranger = person(), person(), person()
    kids = [child(dad, mom), child(dad, mom)]
    g = np.array([h[0] + h[1] for h in (dad, mom, *kids, stranger, stranger)])
    g[rng.random(g.shape) < 0.01] = 3  # 1% missing
    return ["dad", "mom", "kid1", "kid2", "stranger", "stranger_dup"], g


def test_king_relatedness_by_relationship():
    names, g = cohort()
    rel = pair_counts(g).relatedness
    assert rel[0, 2] == pytest.approx(0.5, abs=0.03) and rel[2, 3] == pytest.approx(0.5, abs=0.05)
    assert rel[4, 5] == pytest.approx(1.0, abs=1e-9) and abs(rel[0, 1]) < 0.05


def test_counts_match_a_direct_loop():
    rng = np.random.default_rng(3)
    g = rng.integers(0, 4, size=(4, 300)).astype(np.int8)  # 3 = missing
    c = pair_counts(g, block=64)
    a, b = g[1], g[3]
    both = (a < 3) & (b < 3)
    assert c.n[1, 3] == both.sum()
    assert c.hethet[1, 3] == ((a == 1) & (b == 1)).sum()
    assert c.ibs0[1, 3] == (both & (np.abs(a.astype(int) - b) == 2)).sum()
    assert c.ibs2[1, 3] == (both & (a == b)).sum()
    assert c.het[1, 3] == (both & (a == 1)).sum() and c.het[3, 1] == (both & (b == 1)).sum()


def test_relatedness_without_a_pedigree_names_relatives_and_excludes_nothing():
    names, g = cohort()
    check = relatedness_check(names, g)
    assert check.status == "ok" and check.n_pairs == 15
    kinds = {frozenset((p["sample_a"], p["sample_b"])): p["relationship"] for p in check.pairs}
    assert kinds[frozenset(("dad", "kid1"))] == "parent-child"
    assert kinds[frozenset(("kid1", "kid2"))] == "siblings"
    assert kinds[frozenset(("stranger", "stranger_dup"))] == "duplicate"
    assert frozenset(("dad", "mom")) not in kinds  # unrelated pairs are not kept
    reasons = check.contradicted_pairs
    assert reasons[frozenset(("stranger", "stranger_dup"))].startswith("duplicate samples")
    assert "unexpected parent-child" in reasons[frozenset(("dad", "kid1"))]
    cleaned, record = apply_check(Pedigree.unrelated(names), check)
    assert record == {"excluded_trios": [], "sex_reset": []} and cleaned.founders.all()


def test_relatedness_against_a_pedigree_flags_a_false_parent(tmp_path):
    names, g = cohort()
    ped = tmp_path / "f.ped"
    # kid2's listed father is the stranger.
    ped.write_text(
        "f dad 0 0 1 1\nf mom 0 0 2 1\nf kid1 dad mom 1 1\nf kid2 stranger mom 2 1\nf stranger 0 0 1 1\n"
    )
    check = relatedness_check(names, g, str(ped))
    rows = {frozenset((p["sample_a"], p["sample_b"])): p for p in check.pairs}
    assert not rows[frozenset(("dad", "kid1"))]["contradicts"]
    assert rows[frozenset(("kid2", "stranger"))]["contradicts"]
    assert rows[frozenset(("kid2", "stranger"))]["pedigree_relatedness"] == 0.5
    # The pedigree makes kid1 and kid2 half-siblings; they are full siblings.
    assert rows[frozenset(("kid1", "kid2"))]["pedigree_relatedness"] == 0.25
    assert rows[frozenset(("kid1", "kid2"))]["contradicts"]
    cleaned, record = apply_check(Pedigree.from_ped(str(ped), names), check)
    assert [t["child"] for t in record["excluded_trios"]] == ["kid2"]


def contaminate(g, share=0.4, seed=1):
    """``g`` with a share of its homozygous calls turned het, as a contaminating DNA would."""
    rng = np.random.default_rng(seed)
    out = g.copy()
    out[((g == 0) | (g == 2)) & (rng.random(g.shape) < share)] = 1
    return out


def test_a_contaminated_sample_is_not_judged_and_reads_as_everyones_relative_otherwise():
    names, g = cohort()
    g = np.vstack([g, contaminate(g[4])])  # the stranger, contaminated
    names = [*names, "dirty"]
    rel = pair_counts(g).relatedness
    assert rel[6, 0] > REL_TOLERANCE and rel[6, 1] > REL_TOLERANCE  # the failure being guarded against
    check = relatedness_check(names, g)
    assert [s["sample"] for s in check.excess_het] == ["dirty"]
    assert check.excess_het[0]["het_ratio"] > EXCESS_HET_RATIO and check.excess_het[0]["group"] == "cohort"
    assert all("dirty" not in pair for pair in check.contradicted_pairs)
    kinds = {frozenset((p["sample_a"], p["sample_b"])): p["relationship"] for p in check.pairs}
    assert kinds[frozenset(("kid1", "kid2"))] == "siblings"
    assert kinds[frozenset(("stranger", "stranger_dup"))] == "duplicate"
    assert check.to_dict()["excess_het"] == list(check.excess_het)


def test_a_pedigree_pair_with_a_contaminated_sample_is_kept_but_not_judged(tmp_path):
    names, g = cohort()
    g[2] = contaminate(g[2])  # kid1
    ped = tmp_path / "f.ped"
    ped.write_text("f dad 0 0 1 1\nf mom 0 0 2 1\nf kid1 dad mom 1 1\nf kid2 dad mom 2 1\n")
    check = relatedness_check(names, g, str(ped))
    row = next(p for p in check.pairs if {p["sample_a"], p["sample_b"]} == {"dad", "kid1"})
    assert row["relationship"] == "not judged" and not row["contradicts"]
    assert row["reason"] == "not judged: excess heterozygosity"
    _, record = apply_check(Pedigree.from_ped(str(ped), names), check)
    assert record["excluded_trios"] == []


def test_an_admixed_sample_with_excess_heterozygosity_is_still_judged():
    """Admixture raises heterozygosity but not relatedness to everyone, so it is not read as contamination."""
    names, g = cohort()
    rng = np.random.default_rng(7)
    m = g.shape[1]
    p_home, p_away = rng.uniform(0.05, 0.5, m), rng.uniform(0.5, 0.95, m)
    # One haplotype from each of two populations with different allele frequencies.
    admixed = [(rng.random(m) < p_home).astype(np.int8) + (rng.random(m) < p_away).astype(np.int8) for _ in range(3)]
    g = np.vstack([g, admixed])
    names = [*names, "adm1", "adm2", "adm3"]
    ratio = het_ratio(g)
    assert (ratio[-3:] > EXCESS_HET_RATIO).all()
    assert (median_relatedness(pair_counts(g).relatedness)[-3:] < EXCESS_MEDIAN_REL).all()
    check = relatedness_check(names, g)
    assert check.excess_het == ()
    kinds = {frozenset((p["sample_a"], p["sample_b"])): p["relationship"] for p in check.pairs}
    assert kinds[frozenset(("kid1", "kid2"))] == "siblings"


def test_median_relatedness_is_taken_within_groups():
    rel = np.array(
        [[np.nan, 0.5, 0.0, -0.4], [0.5, np.nan, 0.1, -0.4], [0.0, 0.1, np.nan, -0.3], [-0.4, -0.4, -0.3, np.nan]]
    )
    assert median_relatedness(rel).tolist() == pytest.approx([0.0, 0.1, 0.0, -0.4])
    group = np.array([1, 1, 1, 0])
    assert median_relatedness(rel, group).tolist() == pytest.approx([0.25, 0.3, 0.05, -0.4])


def test_het_ratio_is_judged_within_ancestry_groups():
    rng = np.random.default_rng(5)
    low = (rng.random((30, 5000)) < 0.15).astype(np.int8)  # het share 0.15
    high = (rng.random((10, 5000)) < 0.18).astype(np.int8)  # 1.2x, an ancestry with more hets
    g = np.vstack([low, high])
    cohort_wide = het_ratio(g)
    assert (cohort_wide[30:] > EXCESS_HET_RATIO).all()  # wrongly flagged against the whole cohort
    group = np.r_[np.zeros(30, dtype=np.int64), np.ones(10, dtype=np.int64)]
    assert (het_ratio(g, group) < EXCESS_HET_RATIO).all()
    assert np.isnan(het_ratio(np.full((2, 10), 3, dtype=np.int8))).all()  # nothing called


def test_too_few_sites_is_a_skip():
    names, g = cohort(m=MIN_RELATEDNESS_SITES - 1)
    check = relatedness_check(names, g)
    assert check.status == "skipped" and "too few" in check.reason


# ------------------------------------------------ pedigree kinship
def test_pedigree_kinship_follows_the_recursion(tmp_path):
    ped = tmp_path / "k.ped"
    ped.write_text(
        "\n".join(
            [
                "f gpa 0 0 1 1",
                "f gma 0 0 2 1",
                "f dad gpa gma 1 1",
                "f aunt gpa gma 2 1",
                "f mom 0 0 2 1",
                "f kid dad mom 1 1",
                "f sib dad mom 2 1",
                "f half dad other 2 1",
                "f cousin uncle aunt 1 1",
                "g x 0 0 1 1",
            ]
        )
        + "\n"
    )
    # "other" and "uncle" are named only as parents and are not sequenced.
    samples = ["gpa", "dad", "aunt", "mom", "kid", "sib", "half", "cousin", "x"]
    i = {s: k for k, s in enumerate(samples)}
    expected, parents = pedigree_relations(str(ped), samples)

    def rel(a, b):
        return expected.get(tuple(sorted((i[a], i[b]))), 0.0)

    assert rel("dad", "kid") == 0.5 and rel("dad", "aunt") == 0.5  # parent-child; full siblings
    assert rel("kid", "sib") == 0.5 and rel("kid", "half") == 0.25
    assert rel("gpa", "kid") == 0.25 and rel("aunt", "kid") == 0.25  # grandparent; avuncular
    assert rel("kid", "cousin") == 0.125 and rel("dad", "mom") == 0.0 and rel("kid", "x") == 0.0
    assert tuple(sorted((i["dad"], i["kid"]))) in parents and tuple(sorted((i["gpa"], i["kid"]))) not in parents


# ---------------------------------------------------- through vcq.run
def fake_reference_read(monkeypatch, rows):
    """Replace the shared read of the reference sites with judged ``rows``."""
    import vcq

    def fake(vcf, samples, ped_path, genome, chroms):
        check = PedigreeCheck(status="ok", pairs=tuple(judge_pairs(rows, pedigree_supplied=ped_path is not None)))
        return check, anc.AncestryResult.skipped("not under test")

    monkeypatch.setattr(vcq.api, "_relatedness_and_ancestry", fake)


def test_run_excludes_contradicted_trio(tiny, tiny_kwargs, monkeypatch):
    """A contradicted trio never reaches the transmission counters."""
    import vcq

    vcf = tiny["modes"]["balanced"]["vcf"]
    samples = vcq.api.reader.sample_names(vcf)
    ped = Pedigree.from_ped(tiny["ped"], samples)
    child, father, _mother = (samples[i] for i in ped.trios[0])
    fake_reference_read(monkeypatch, [pair(child, father, 0.0, 0.5, parents=True, ibs0=900)])

    result = vcq.run(vcf, **tiny_kwargs)
    check = result.pedigree_check
    assert check["status"] == "ok" and [t["child"] for t in check["excluded_trios"]] == [child]
    assert result.meta["n_trios"] == result.meta["n_trios_listed"] - 1 == len(ped.trios) - 1
    transmission = next(e for e in result.estimates if e.estimator == "transmission")
    assert len(transmission.details["per_trio_common"]) == len(ped.trios) - 1
    assert "1 trios excluded" in result.summary()


def test_run_checks_pedigree_sex_after_the_scan(tiny, tiny_kwargs, tmp_path, monkeypatch):
    """The sex check reads the scan's X counts; a sample listed with the wrong sex is reset and re-inferred."""
    import vcq

    lines = open(tiny["ped"]).read().splitlines()
    fields = lines[0].split()
    flipped = {"1": "2", "2": "1"}[fields[4]]
    lines[0] = " ".join([*fields[:4], flipped, *fields[5:]])
    ped = tmp_path / "flipped.ped"
    ped.write_text("\n".join(lines) + "\n")
    fake_reference_read(monkeypatch, [])

    result = vcq.run(tiny["modes"]["balanced"]["vcf"], **{**tiny_kwargs, "pedigree": str(ped)})
    check = result.pedigree_check
    assert check["sex_reset"] == [fields[1]] and check["n_sex_errors"] == 1
    row = next(r for r in check["sex"] if r["sample"] == fields[1])
    assert row["ped_sex"] != row["predicted_sex"] and row["contradicts"]
    sample = next(r for r in result.samples if r["sample"] == fields[1])
    assert sample["sex"] == {"1": "male", "2": "female"}[fields[4]]  # re-inferred from X


def test_run_prunes_close_relatives_from_every_frequency(tiny, tiny_kwargs, monkeypatch):
    """A duplicate and a sibling pair among founders leave the unrelated set (decisions 0012, 0033)."""
    import vcq

    vcf = tiny["modes"]["balanced"]["vcf"]
    fake_reference_read(monkeypatch, [pair("U000", "U001", 0.99, 0.0), pair("U002", "U003", 0.5, 0.0, ibs0=200)])
    result = vcq.run(vcf, **tiny_kwargs)
    baseline = vcq.run(vcf, **{**tiny_kwargs, "peddy": False})

    spectrum = result.spectrum
    assert spectrum["status"] == "pruned" and len(spectrum["pruned"]) == 2
    assert {p["sample"] for p in spectrum["pruned"]} <= {"U000", "U001", "U002", "U003"}
    assert result.meta["n_spectrum"] == result.meta["n_founders"] - 2
    assert baseline.spectrum["status"] == "not pruned" and "disabled by user" in baseline.spectrum["reason"]
    assert baseline.meta["n_spectrum"] == baseline.meta["n_founders"]
    assert result.meta["n_founders"] == baseline.meta["n_founders"]
    # Singletons are those of the unrelated set: pruned samples carry none,
    # and the rate that scales the error fractions is over the set.
    pruned = {p["sample"] for p in spectrum["pruned"]}
    rows = {r["sample"]: r for r in result.samples}
    assert all(rows[name]["singletons"] == 0 for name in pruned)
    kept = [r["singletons"] for r in result.samples if r["founder"] and r["sample"] not in pruned]
    assert result.meta["singletons_per_mb"] == pytest.approx(np.mean(kept) / result.meta["autosome_mb"])
    assert result.meta["singletons_per_mb"] != baseline.meta["singletons_per_mb"]


def test_run_without_the_reference_panel_records_the_skip(tiny, tiny_kwargs, monkeypatch):
    import vcq

    monkeypatch.setitem(anc.SITE_LISTS, "sim", "GRCH38.sites")
    monkeypatch.setattr(anc, "load_reference", lambda build: None)
    result = vcq.run(tiny["modes"]["balanced"]["vcf"], **tiny_kwargs)
    assert result.pedigree_check["status"] == "skipped" and "not installed" in result.pedigree_check["reason"]
    assert result.ancestry["status"] == "skipped" and "not installed" in result.ancestry["reason"]
    assert result.meta["n_trios"] == result.meta["n_trios_listed"] > 0
    assert "transmission" in {e.estimator for e in result.estimates}
    assert "not checked: the 1000 Genomes reference panel" in result.summary()


# ------------------------------------------------------ turning it off
def test_cli_no_peddy_flag_parses():
    from vcq.cli import build_parser

    parser = build_parser()
    assert parser.parse_args(["run", "x.vcf.gz", "--out", "o"]).peddy is True
    assert parser.parse_args(["run", "x.vcf.gz", "--out", "o", "--no-peddy"]).peddy is False


def test_run_with_checks_disabled_records_skip_and_never_reads_the_sites(tiny, tiny_kwargs, monkeypatch):
    import vcq

    def boom(*args, **kwargs):
        raise AssertionError("the reference sites must not be read when disabled")

    monkeypatch.setattr(vcq.api, "_relatedness_and_ancestry", boom)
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
