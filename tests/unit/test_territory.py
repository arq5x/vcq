import pytest

from vcq.config import B37, GRCH38, SIMULATED, UsageError
from vcq.scan.plan import scanned_mb
from vcq.scan.territory import Territory


def write(tmp_path, text, name="t.bed"):
    p = tmp_path / name
    p.write_text(text)
    return str(p)


def test_from_bed_pads_then_merges(tmp_path):
    t = Territory.from_bed(write(tmp_path, "chr1\t100\t200\nchr1\t290\t400\n"), 50, GRCH38)
    assert t.intervals["1"].tolist() == [[51, 450]]  # 101-200 and 291-400 padded by 50 touch
    assert t.autosome_mb == pytest.approx(400 / 1e6)


def test_from_bed_zero_padding_keeps_bed_coordinates(tmp_path):
    t = Territory.from_bed(write(tmp_path, "chr1\t0\t10\n"), 0, GRCH38)
    assert t.intervals["1"].tolist() == [[1, 10]]


def test_from_bed_matches_either_naming(tmp_path):
    a = Territory.from_bed(
        write(tmp_path, "chr1\t100\t200\nchrX\t5000000\t5000100\n", "a.bed"), 50, GRCH38
    )
    b = Territory.from_bed(
        write(tmp_path, "1\t100\t200\nX\t5000000\t5000100\n", "b.bed"), 50, B37
    )
    assert a.fingerprint() == b.fingerprint()
    assert a.contains("1", 150) and a.contains("chr1", 150) and not a.contains("chr1", 1000)


def test_x_mb_removes_par(tmp_path):
    t = Territory.from_bed(
        write(tmp_path, "chrX\t10000\t10100\nchrX\t5000000\t5000100\n"), 0, GRCH38
    )
    assert t.x_mb == pytest.approx(100 / 1e6)  # the first interval is in PAR1


def test_from_bed_drops_unanalysed_contigs(tmp_path):
    t = Territory.from_bed(
        write(tmp_path, "chr1\t0\t10\nchrY\t0\t10\nchrUn_x\t0\t5\nchrM\t1\t5\n"), 0, GRCH38
    )
    assert list(t.intervals) == ["1"]
    assert t.source["dropped_contigs"] == ["chrM", "chrUn_x", "chrY"]
    assert t.source["n_dropped_intervals"] == 3


def test_from_bed_tolerates_headers_crlf_extra_columns(tmp_path):
    text = "track name=x\r\nbrowser position chr1\r\n# c\r\nchr1 300 400 exon1 0 +\r\nchr1\t100\t250\tx\r\n"
    t = Territory.from_bed(write(tmp_path, text), 0, GRCH38)
    assert t.intervals["1"].tolist() == [[101, 250], [301, 400]]


def test_from_bed_clips_past_contig_end(tmp_path):
    t = Territory.from_bed(write(tmp_path, "chr21\t46709900\t46709983\n"), 50, GRCH38)
    assert t.intervals["21"][-1, 1] == 46_709_983 and t.source["n_clipped"] == 1


@pytest.mark.parametrize(
    "text, where",
    [
        ("chr1\tx\t10\n", ":1"),
        ("chr1\t10\t10\n", ":1"),
        ("chr1\t5\n", ":1"),
        ("chrY\t0\t10\n", "no interval"),
    ],
)
def test_from_bed_errors(tmp_path, text, where):
    with pytest.raises(UsageError, match=where):
        Territory.from_bed(write(tmp_path, text), 0, GRCH38)
    with pytest.raises(UsageError):
        Territory.from_bed(str(tmp_path / "missing.bed"), 0, GRCH38)


def test_from_bed_negative_padding(tmp_path):
    with pytest.raises(UsageError):
        Territory.from_bed(write(tmp_path, "chr1\t0\t10\n"), -1, GRCH38)


def test_genome_territory_equals_whole_contigs():
    regions = [("chr1", 1, 1_000_000), ("chrX", 1, 3_000_000)]
    t = Territory.from_regions(regions, GRCH38)
    assert (t.autosome_mb, t.x_mb) == scanned_mb(regions, GRCH38)
    assert t.assay == "genome" and t.spans(["chr1"]) == [("chr1", 1, 1_000_000)]


def test_covering_keeps_full_fingerprint(tmp_path):
    t = Territory.from_bed(write(tmp_path, "chr1\t0\t10\nchr2\t0\t10\n"), 0, GRCH38)
    c = t.covering(["chr2"])
    assert list(c.intervals) == ["2"]
    assert c.full_fingerprint == t.fingerprint() != c.fingerprint()
    assert c.lengths(["chr1", "chr2"]) == {"chr2": 10}
    # The unrestricted size is kept in source, also through a second covering().
    assert c.source["full_autosome_mb"] == t.autosome_mb == 20 / 1e6 and c.autosome_mb == 10 / 1e6
    assert c.covering(["chr2"]).source["full_autosome_mb"] == 20 / 1e6
    assert c.to_dict()["full_x_mb"] == 0


def test_bases_counts_overlap():
    t = Territory.from_regions([("chr1", 101, 200), ("chr1", 301, 400)], SIMULATED, assay="exome")
    assert t.bases("chr1", 150, 350) == 51 + 50 and t.bases("chr2", 1, 10) == 0


def test_subtract_and_intersect_split_a_territory_exactly():
    t = Territory.from_regions([("chr1", 1, 100), ("chr2", 1, 50)], GRCH38)
    d = Territory.from_regions([("1", 41, 60), ("chr1", 91, 200), ("chr3", 1, 10)], GRCH38)
    main, hard = t.subtract(d), t.intersect(d)
    assert main.intervals["1"].tolist() == [[1, 40], [61, 90]]
    assert main.intervals["2"].tolist() == [[1, 50]]
    assert hard.intervals["1"].tolist() == [[41, 60], [91, 100]]
    assert "2" not in hard.intervals and "3" not in hard.intervals
    assert main.total_bp() + hard.total_bp() == t.total_bp()


def test_subtract_intersect_keep_identity_of_self():
    t = Territory.from_regions([("1", 1, 100)], GRCH38, "exome", {"targets": "x.bed"})
    t = Territory(t.assay, t.intervals, t.genome, t.source, "abc")
    d = Territory.from_regions([("1", 1, 100)], GRCH38)
    for r in (t.subtract(d), t.intersect(d)):
        assert (r.assay, r.genome, r.source, r.full_fingerprint) == (
            "exome", GRCH38, {"targets": "x.bed"}, "abc",
        )
    assert t.subtract(d).intervals == {}
