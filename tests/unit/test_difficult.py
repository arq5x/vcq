import gzip
import json

import pytest

from vcq.config import B37, GRCH37, GRCH38, SIMULATED, UsageError
from vcq.scan.difficult import CATEGORIES, DifficultRegions
from vcq.scan.territory import Territory

BED = (
    "track name=x\n"
    "# comment\n"
    "chr1\t1000\t2000\tsegdup\n"
    "chr1\t1500\t1600\tlocus\t17q21.31\t17q21.31 (MAPT, KANSL1, LRRC37A)\n"
    "chr2\t0\t100\n"
    "chrUn_x\t0\t100\tsegdup\n"
)


def write(tmp_path, text, name="d.bed"):
    p = tmp_path / name
    p.write_text(text)
    return str(p)


def by_key(dr):
    return {r.key: r for r in dr.regions}


def test_bed_columns_make_categories_and_named_loci(tmp_path):
    dr = DifficultRegions.from_beds([write(tmp_path, BED)], GRCH38, with_par=False)
    regs = by_key(dr)
    assert set(regs) == {"segdup", "locus:17q21.31", "user"}
    assert regs["segdup"].category == "segdup"
    assert regs["locus:17q21.31"].category == "locus"
    assert regs["locus:17q21.31"].label == "17q21.31 (MAPT, KANSL1, LRRC37A)"
    assert regs["user"].intervals.intervals["2"].tolist() == [[1, 100]]
    assert regs["segdup"].intervals.intervals["1"].tolist() == [[1001, 2000]]
    assert "segdup" in CATEGORIES and "user" in CATEGORIES


def test_locus_label_falls_back_to_name(tmp_path):
    dr = DifficultRegions.from_beds([write(tmp_path, "chr1\t0\t10\tlocus\tFOO\n")], GRCH38, False)
    assert by_key(dr)["locus:FOO"].label == "FOO"


def test_gzip_and_plain_beds_agree(tmp_path):
    plain = write(tmp_path, BED)
    gz = tmp_path / "d.bed.gz"
    with gzip.open(gz, "wt") as fh:
        fh.write(BED)
    a = DifficultRegions.from_beds([plain], GRCH38)
    b = DifficultRegions.from_beds([str(gz)], GRCH38)
    assert a.fingerprint() == b.fingerprint()


def test_malformed_line_names_path_and_line(tmp_path):
    p = write(tmp_path, "chr1\t0\t10\tsegdup\nchr1\tx\t10\n")
    with pytest.raises(UsageError, match=r"d\.bed:2"):
        DifficultRegions.from_beds([p], GRCH38)


def test_par_is_added_from_the_build(tmp_path):
    p = write(tmp_path, "chr1\t0\t10\tsegdup\n")
    dr = DifficultRegions.from_beds([p], GRCH38)
    par = by_key(dr)["par"]
    assert par.category == "par"
    assert par.intervals.intervals["X"].tolist() == [list(s) for s in GRCH38.par]
    assert "par" not in by_key(DifficultRegions.from_beds([p], GRCH38, with_par=False))
    assert "par" not in by_key(DifficultRegions.from_beds([p], SIMULATED))  # no PAR defined


def test_classify_returns_every_region_holding_a_site(tmp_path):
    dr = DifficultRegions.from_beds([write(tmp_path, BED)], GRCH38, with_par=False)
    keys = [r.key for r in dr.regions]
    both = dr.classify("chr1", 1550)
    assert {keys[i] for i in both} == {"segdup", "locus:17q21.31"}
    assert [keys[i] for i in dr.classify("1", 1200)] == ["segdup"]
    assert dr.classify("1", 5000) == ()
    assert dr.classify("chr3", 5) == ()


def test_chr_and_bare_names_give_one_fingerprint(tmp_path):
    a = DifficultRegions.from_beds([write(tmp_path, BED, "a.bed")], GRCH37)
    b = DifficultRegions.from_beds([write(tmp_path, BED.replace("chr", ""), "b.bed")], B37)
    assert a.fingerprint() == b.fingerprint()


def test_fingerprint_changes_with_intervals(tmp_path):
    a = DifficultRegions.from_beds([write(tmp_path, "chr1\t0\t10\tsegdup\n", "a.bed")], GRCH38)
    b = DifficultRegions.from_beds([write(tmp_path, "chr1\t0\t11\tsegdup\n", "b.bed")], GRCH38)
    assert a.fingerprint() != b.fingerprint()


def test_union_counts_overlap_once(tmp_path):
    p = write(tmp_path, "chr1\t0\t100\tsegdup\nchr1\t50\t150\tfalse_dup\n")
    dr = DifficultRegions.from_beds([p], GRCH38, with_par=False)
    assert dr.union().total_bp() == 150
    assert sum(r.intervals.total_bp() for r in dr.regions) == 200


def test_restricted_intersects_and_keeps_bundle_fingerprint(tmp_path):
    dr = DifficultRegions.from_beds([write(tmp_path, BED)], GRCH38)
    keep = Territory.from_regions([("1", 1, 1500)], GRCH38)
    sub = dr.restricted(keep)
    assert by_key(sub)["segdup"].intervals.total_bp() == 500
    assert sub.fingerprint() != dr.fingerprint()
    assert sub.bundle_fingerprint() == dr.bundle_fingerprint()
    assert sub.restricted(keep).bundle_fingerprint() == dr.bundle_fingerprint()


def test_to_meta_is_json_serialisable(tmp_path):
    dr = DifficultRegions.from_beds([write(tmp_path, BED)], GRCH38)
    meta = dr.to_meta()
    json.dumps(meta)
    assert meta["fingerprint"] == dr.fingerprint()
    assert meta["sources"] == list(dr.sources)
    seg = next(r for r in meta["regions"] if r["key"] == "segdup")
    assert seg == {"key": "segdup", "category": "segdup", "label": "segdup", "bp": 1000}


def test_combine_merges_regions_and_accepts_none(tmp_path):
    a = DifficultRegions.from_beds([write(tmp_path, "chr1\t0\t100\tsegdup\n", "a.bed")], GRCH38, False)
    b = DifficultRegions.from_beds([write(tmp_path, "chr1\t50\t150\tsegdup\n", "b.bed")], GRCH38, False)
    c = DifficultRegions.combine(a, b)
    assert by_key(c)["segdup"].intervals.total_bp() == 150
    assert c.sources == a.sources + b.sources
    assert DifficultRegions.combine(a, None) is a
    assert DifficultRegions.combine(None, b) is b
    assert DifficultRegions.combine(None, None) is None


def test_shipped_is_none_without_a_bundled_file():
    assert DifficultRegions.shipped(SIMULATED) is None


def test_tab_separated_label_keeps_its_spaces(tmp_path):
    p = write(tmp_path, "chr6\t0\t10\tsegdup\t6p21.3\t6p21.3 (MHC, including the HLA genes)\n")
    dr = DifficultRegions.from_beds([p], GRCH38, with_par=False)
    assert by_key(dr)["locus:6p21.3"].label == "6p21.3 (MHC, including the HLA genes)"
    assert by_key(dr)["locus:6p21.3"].category == "locus"


@pytest.mark.parametrize(
    "line",
    ["chr1\t5\n", "chr1\t10\t10\tsegdup\n", "chr1\t0\t10\tbogus\n", "chr1\t0\t10\tlocus\n"],
)
def test_bad_lines_raise_usage_error_with_location(tmp_path, line):
    with pytest.raises(UsageError, match=r"d\.bed:1"):
        DifficultRegions.from_beds([write(tmp_path, line)], GRCH38)
