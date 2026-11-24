"""AD is decoded once per record and matches cyvcf2's per-allele depth properties."""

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
