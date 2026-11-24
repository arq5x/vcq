"""Compute modes: sketch, quick, full."""

from __future__ import annotations

import math  # noqa: F401  (used by later-task tests)

import pytest  # noqa: F401  (used by later-task tests)

import vcq  # noqa: F401  (used by later-task tests)
from vcq.scan import reader


def test_contig_names_lists_every_declared_contig(tiny):
    path = tiny["modes"]["balanced"]["vcf"]
    names = reader.contig_names(path)
    assert "chr1" in names and "chrX" in names


def test_scan_with_regions_covers_only_those_windows(tiny):
    from vcq.config import BUILDS, RunConfig
    from vcq.scan import scan
    from vcq.scan.sketch import Pedigree

    path = tiny["modes"]["balanced"]["vcf"]
    ped = Pedigree.unrelated(reader.sample_names(path))
    cfg = RunConfig(genome=BUILDS["sim"], window=200_000)
    full = scan(path, ped, cfg).counters
    one_window = scan(path, ped, cfg, regions=["chr1:1-200000"]).counters
    assert 0 < one_window.n_sites < full.n_sites


def test_scan_with_regions_is_deterministic(tiny):
    import numpy as np

    from vcq.config import BUILDS, RunConfig
    from vcq.scan import scan
    from vcq.scan.sketch import Pedigree

    path = tiny["modes"]["balanced"]["vcf"]
    ped = Pedigree.unrelated(reader.sample_names(path))
    cfg = RunConfig(genome=BUILDS["sim"], window=200_000)
    regions = ["chr1:1-200000", "chr2:1-200000"]
    a = scan(path, ped, cfg, regions=regions).counters
    b = scan(path, ped, cfg, regions=regions).counters
    assert np.array_equal(a.het, b.het) and a.n_sites == b.n_sites
