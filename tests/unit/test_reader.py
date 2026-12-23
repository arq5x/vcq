"""Reader helpers: AD decoded once per record, and contigs that hold records."""

from __future__ import annotations

import numpy as np

from vcq.scan.reader import _depths

MISSING32, END32 = np.iinfo(np.int32).min, np.iinfo(np.int32).min + 1


class Record:
    """Stand-in for a cyvcf2 Variant: a FORMAT AD array and the two depth properties."""

    def __init__(self, ad):
        self.ad = ad
        self.gt_ref_depths = np.array([7, 7], dtype=np.int32)
        self.gt_alt_depths = np.array([8, 8], dtype=np.int32)

    def format(self, field):
        assert field == "AD"
        return self.ad


def test_missing_and_end_of_vector_read_as_minus_one():
    ad = np.array([[10, 3], [MISSING32, MISSING32], [5, END32], [0, 0]], dtype=np.int32)
    ref, alt = _depths(Record(ad))
    assert ref.tolist() == [10, -1, 5, 0] and alt.tolist() == [3, -1, -1, 0]
    # Sums stay small: a missing pair must not wrap around int32.
    assert (ref + alt).tolist() == [13, -2, 4, 0]


def test_records_without_usable_ad_fall_back_to_the_properties():
    for ad in (None, np.array([[4], [2]], dtype=np.int32), np.array([1, 2], dtype=np.int32)):
        ref, alt = _depths(Record(ad))
        assert ref.tolist() == [7, 7] and alt.tolist() == [8, 8]


def test_only_contigs_with_records_are_listed(tmp_path):
    from vcq.scan.reader import contigs_with_records
    from vcq.simulate import _write_vcf

    g = np.array([0, 1, 2], dtype=np.int8)
    rows = [(c, p, "A", "G", g, None, None) for c, p in (("chr1", 100), ("chr1", 200), ("chr3", 50))]
    path = str(tmp_path / "x.vcf.gz")
    _write_vcf(path, ["a", "b", "c"], {"chr1": 1000, "chr2": 1000, "chr3": 1000, "chrUn_x": 500}, rows, with_ad=False)
    assert contigs_with_records(path, ["chr1", "chr2", "chr3", "chrUn_x"]) == ["chr1", "chr3"]
    assert contigs_with_records(path, ["chr2"]) == []


def test_records_at_one_position_are_marked_as_sharing_it(tmp_path):
    from vcq.scan.reader import iter_sites
    from vcq.simulate import _write_vcf

    g = np.array([0, 1, 2], dtype=np.int8)
    spots = [("chr1", 100, "A", "G"), ("chr1", 200, "A", "AT"), ("chr1", 200, "A", "ATT"), ("chr1", 200, "A", "C"),
             ("chr1", 300, "A", "G"), ("chr2", 300, "A", "G"), ("chr2", 400, "A", "G"), ("chr2", 400, "A", "T")]
    rows = [(c, p, r, a, g, None, None) for c, p, r, a in spots]
    path = str(tmp_path / "x.vcf.gz")
    _write_vcf(path, ["a", "b", "c"], {"chr1": 1000, "chr2": 1000}, rows, with_ad=False)
    sites = [s for s in iter_sites(path) if s is not None]
    assert [(s.chrom, s.pos, s.alt) for s in sites] == [(c, p, a) for c, p, _, a in spots]
    assert [s.shares_position for s in sites] == [False, True, True, True, False, False, True, True]


def test_spectrum_classes_fold_reverse_complements():
    from vcq.scan.counters import SPECTRUM_CLASSES, spectrum_class

    name = lambda r, a: SPECTRUM_CLASSES[spectrum_class(r, a)]  # noqa: E731
    assert name("C", "A") == name("G", "T") == "C>A"
    assert name("T", "C") == name("a", "g") == "T>C"
    assert name("A", "AT") == "ins" and name("AT", "A") == "del"
    assert name("AC", "GT") == name("N", "A") == name("A", "*") == name("A", "<DEL>") == "other"
