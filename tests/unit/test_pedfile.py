"""Consistency checks on the PED file, and kinship across family IDs."""

from __future__ import annotations

from vcq.headline import red_flags
from vcq.scan.kinship import pedigree_relations
from vcq.scan.pedfile import linked_families, loop_links, ped_issues, read_rows


def write(tmp_path, lines):
    path = tmp_path / "x.ped"
    path.write_text("\n".join(lines) + "\n")
    return str(path)


def test_a_clean_pedigree_has_no_issues(tmp_path):
    ped = write(tmp_path, ["f dad 0 0 1 0", "f mom 0 0 2 0", "f kid dad mom 1 0"])
    assert ped_issues(ped, ["dad", "mom", "kid"]) == []


def test_a_header_line_is_not_a_sample(tmp_path):
    ped = write(tmp_path, ["FID IID PID MID SEX PHENO", "f dad 0 0 1 0"])
    assert [r.sample for r in read_rows(ped)] == ["dad"]


def test_each_kind_of_issue_is_found(tmp_path):
    ped = write(
        tmp_path,
        [
            "a gpa 0 0 1 0",
            "b dad gpa 0 2 0",  # filed under b, father in a; and coded female
            "b mom 0 0 2 0",
            "b kid dad mom 1 0",
            "b kid dad mom 1 0",  # duplicate row
            "c p q 0 1 0",  # p and q are each other's father
            "c q p 0 1 0",
            "c orphan ghost 0 1 0",  # ghost has no row
        ],
    )
    issues = {i["key"]: i for i in ped_issues(ped, ["gpa", "dad", "mom", "kid", "extra"])}
    assert set(issues) == {"cross_family", "parent_sex", "duplicate_id", "loop", "parent_no_row", "not_in_ped"}
    assert issues["cross_family"]["examples"] == ["dad (b) to father gpa (a)"]
    assert issues["parent_sex"]["examples"] == ["dad (father, coded female)"]
    assert issues["duplicate_id"]["examples"] == ["kid"]
    assert issues["loop"]["count"] == 1
    assert issues["parent_no_row"]["examples"] == ["ghost"]
    assert issues["not_in_ped"]["examples"] == ["extra"]
    assert issues["cross_family"]["text"].startswith("1 parent link crosses family IDs")


def test_examples_are_capped_and_the_rest_counted(tmp_path):
    ped = write(tmp_path, ["a p 0 0 1 0"] + [f"b k{i} p 0 1 0" for i in range(5)])
    [issue] = ped_issues(ped, ["p"] + [f"k{i}" for i in range(5)])
    assert issue["count"] == 5 and len(issue["examples"]) == 3 and issue["text"].endswith("and 2 more")


def test_families_are_joined_by_parent_links_not_family_ids(tmp_path):
    rows = read_rows(write(tmp_path, ["a gpa 0 0 1 0", "b dad gpa 0 1 0", "c x 0 0 1 0"]))
    fam = linked_families(rows)
    assert fam["gpa"] == fam["dad"] != fam["x"]


def test_a_loop_is_found_and_broken(tmp_path):
    rows = read_rows(write(tmp_path, ["f a b 0 1 0", "f b c 0 1 0", "f c a 0 1 0", "f d 0 0 1 0"]))
    loops = loop_links(rows)
    assert len(loops) == 1 and next(iter(loops))[0] in {"a", "b", "c"}


def test_expected_relatedness_follows_a_parent_in_another_family(tmp_path):
    ped = write(tmp_path, ["a gpa 0 0 1 0", "b dad gpa 0 1 0", "b mom 0 0 2 0", "b kid dad mom 1 0"])
    samples = ["gpa", "dad", "mom", "kid"]
    expected, parents = pedigree_relations(ped, samples)
    assert expected[(0, 1)] == 0.5 and expected[(0, 3)] == 0.25  # parent-child, grandparent across IDs
    assert (0, 1) in parents


def test_expected_relatedness_survives_a_loop(tmp_path):
    ped = write(tmp_path, ["f a b 0 1 0", "f b a 0 1 0", "f c a 0 1 0"])
    expected, _ = pedigree_relations(ped, ["a", "b", "c"])
    assert expected  # no infinite recursion; some relationship remains


def test_ped_issues_become_red_flags():
    result = {
        "pedigree_check": {
            "status": "skipped",
            "ped_issues": [{"key": "cross_family", "count": 2, "examples": [], "text": "2 parent links cross"}],
        }
    }
    assert {"key": "ped_cross_family", "text": "2 parent links cross"} in red_flags(result)
