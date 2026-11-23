"""Variant-class groundwork for the per-stratum axis (roadmap item 3).

Each biallelic site is one of SNV, insertion, deletion, or MNV. This is the
first member of the stratum axis; estimators do not yet split by it.
"""

from __future__ import annotations

from vcq.scan.counters import DEL, INS, MNV, SNV, variant_class


def test_single_base_substitution_is_snv():
    assert variant_class("A", "G") == SNV


def test_longer_alt_is_insertion():
    assert variant_class("A", "AT") == INS


def test_longer_ref_is_deletion():
    assert variant_class("AT", "A") == DEL


def test_equal_length_multibase_is_mnv():
    assert variant_class("AT", "GC") == MNV
