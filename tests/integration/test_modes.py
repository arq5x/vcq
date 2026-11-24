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
