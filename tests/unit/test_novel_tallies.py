"""Genotype and het-depth tallies at variants absent from gnomAD."""

from __future__ import annotations

from dataclasses import replace

import numpy as np

from vcq.config import SIMULATED, RunConfig
from vcq.expectations.known import KeyLookup, KnownVariants
from vcq.scan.counters import Accumulator
from vcq.scan.reader import Site
from vcq.scan.sketch import Pedigree

N = 3
PED = Pedigree(
    samples=("a", "b", "c"),
    founders=np.array([True] * N),
    trios=np.zeros((0, 3), dtype=int),
    sex=np.array([1, 2, 1], dtype=np.int8),
)
#: gnomAD holds only chr1:200, so chr1:100 is absent.
CONFIG = replace(
    RunConfig(genome=SIMULATED, window=1000, ab_bins=10),
    known=KeyLookup(KnownVariants.from_variants([("chr1", 200, "A", "G")])),
)


def make_site(gt, ad_ref, ad_alt):
    as_array = lambda x: None if x is None else np.array(x, dtype=np.int32)  # noqa: E731
    return Site("chr1", 100, "A", "G", True, True, np.array(gt, dtype=np.int8), as_array(ad_ref), as_array(ad_alt))


def counting(sites):
    acc = Accumulator(PED, CONFIG, None)
    for s in sites:
        acc.add(s)
    return acc.counters


def test_absent_site_records_genotypes_and_het_depths():
    c = counting([make_site(gt=[1, 2, 0], ad_ref=[6, 0, 9], ad_alt=[4, 8, 0])])
    assert c.novel_sites == [("chr1", 100, "A", "G", 2, 1, 1, 1, 4, 10)]


def test_absent_site_without_ad_keeps_depths_zero():
    c = counting([make_site(gt=[1, 1, 0], ad_ref=None, ad_alt=None)])
    assert c.novel_sites[0][5:] == (1, 2, 0, 0, 0)


def test_missing_ad_at_a_het_counts_as_zero_reads():
    c = counting([make_site(gt=[1, 1, 0], ad_ref=[6, -1, 9], ad_alt=[4, -1, 0])])
    assert c.novel_sites[0][8:] == (4, 10)
