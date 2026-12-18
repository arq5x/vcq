"""Per-chromosome expectations in the chromosome table (docs/decisions/0022)."""

from __future__ import annotations

import dataclasses

import numpy as np
import pytest

from vcq.api import _chromosome_table
from vcq.config import BUILDS
from vcq.expectations.gnomad import build_provider
from vcq.scan.ancestry import AncestryResult
from vcq.scan.counters import Counters
from vcq.scan.sketch import Pedigree
from vcq.scan.territory import Territory

GENOME = BUILDS["GRCh38"]
LENGTHS = {"chr1": 1_000_000, "chr2": 2_000_000}


def _counters(per_mb: dict[str, list[float]]) -> Counters:
    n = len(next(iter(per_mb.values())))
    c = Counters(n_samples=n, n_founders=n, n_trios=0, ab_bins=20)
    c.chrom_nonref = {k: np.array(v) * LENGTHS[k] / 1e6 for k, v in per_mb.items()}
    return c


def _ancestry(labels: list[str]) -> AncestryResult:
    n = len(labels)
    return AncestryResult(
        status="ok",
        reason="",
        samples=[f"s{i}" for i in range(n)],
        label=np.array(labels),
        probability=np.full(n, 0.99),
        pcs=np.zeros((n, 4)),
        n_sites=20000,
    )


def _bundle():
    """afr: 3.0 per Mb on chr1, 1.0 on chr2; nfe: half of each."""
    sites = []
    for i in range(30):
        sites.append({"afr": (100, 2000, 0), "nfe": (50, 2000, 0), "variant": ("chr1", 10 + i, "A", "G")})
    for i in range(20):
        sites.append({"afr": (100, 2000, 0), "nfe": (50, 2000, 0), "variant": ("chr2", 10 + i, "A", "G")})
    territory = Territory.from_regions([("chr1", 1, 1_000_000), ("chr2", 1, 2_000_000)], GENOME)
    return build_provider(sites, {"afr": 0.5, "nfe": 0.5}, territory=territory)


def test_without_a_bundle_each_chromosome_is_compared_with_its_own_median():
    # chr1 is three times as dense as chr2 in everyone; sample 0 is low on chr2 only.
    table = _chromosome_table(
        _counters({"chr1": [3.0, 3.0, 3.0, 3.0], "chr2": [0.5, 1.0, 1.0, 1.0]}),
        Pedigree.unrelated([f"s{i}" for i in range(4)]),
        LENGTHS,
        GENOME,
        None,
    )
    ratio = dict(zip(table["names"], table["ratio"]))
    assert ratio["chr1"] == [1.0, 1.0, 1.0, 1.0]  # no hot column from chromosome biology
    assert ratio["chr2"] == [0.5, 1.0, 1.0, 1.0]  # the sample-level event remains
    assert table["expected_per_mb"] == {"chr1": 3.0, "chr2": 1.0}
    assert table["reference"] == "ancestry-group median per chromosome"


def test_a_per_contig_bundle_gives_each_sample_its_groups_chromosome_density():
    labels = ["AFR", "EUR", "AMR"]
    table = _chromosome_table(
        _counters({"chr1": [3.0, 1.5, 3.0], "chr2": [1.0, 0.5, 0.5]}),
        Pedigree.unrelated([f"s{i}" for i in range(3)]),
        LENGTHS,
        GENOME,
        _bundle(),
        _ancestry(labels),
    )
    ratio = dict(zip(table["names"], table["ratio"]))
    assert ratio["chr1"] == pytest.approx([1.0, 1.0, 3.0 / 2.25], abs=1e-3)  # AMR uses the 50:50 mix
    assert ratio["chr2"] == pytest.approx([1.0, 1.0, 0.5 / 0.75], abs=1e-3)
    assert table["reference"] == "gnomAD per chromosome"
    assert table["expected_by_group"]["AFR"] == {"chr1": 3.0, "chr2": 1.0}
    assert table["expected_by_group"]["EUR"] == {"chr1": 1.5, "chr2": 0.5}
    assert "AMR" not in table["expected_by_group"]


def test_gnomad_status_gives_each_chromosomes_share_of_calls():
    c = _counters({"chr1": [3.0, 3.0], "chr2": [1.0, 1.0]})  # 6 and 4 calls in total
    c.chrom_gnomad_filtered = {"chr1": np.array([1, 0])}
    c.chrom_novel = {"chr1": np.array([0, 1]), "chr2": np.array([1, 0])}
    args = (c, Pedigree.unrelated(["a", "b"]), LENGTHS, GENOME, None)
    status = _chromosome_table(*args, gnomad_status=True)["gnomad_status"]
    assert status["chr1"] == {
        "calls": 6, "pass": round(4 / 6, 4), "filtered": round(1 / 6, 4), "absent": round(1 / 6, 4)
    }
    assert status["chr2"] == {"calls": 4, "pass": 0.75, "filtered": 0.0, "absent": 0.25}
    assert _chromosome_table(*args)["gnomad_status"] is None


def test_ratio_at_pass_variants_leaves_out_calls_gnomad_filtered_or_lacks():
    # Both samples match gnomAD at PASS variants; sample 0 also has calls at
    # variants gnomAD filtered (chr1) and lacks (chr2), which make it hot in `ratio`.
    c = _counters({"chr1": [4.0, 1.5], "chr2": [1.5, 0.5]})
    c.chrom_gnomad_filtered = {"chr1": np.array([1, 0])}  # 1 call per Mb on chr1
    c.chrom_novel = {"chr2": np.array([1, 0])}  # 0.5 per Mb on chr2
    args = (c, Pedigree.unrelated(["a", "b"]), LENGTHS, GENOME, _bundle(), _ancestry(["AFR", "EUR"]))
    table = _chromosome_table(*args, gnomad_status=True)
    ratio = dict(zip(table["names"], table["ratio"]))
    at_pass = dict(zip(table["names"], table["ratio_pass"]))
    assert ratio["chr1"] == pytest.approx([4.0 / 3.0, 1.0], abs=1e-3)
    assert ratio["chr2"] == pytest.approx([1.5, 1.0], abs=1e-3)
    assert at_pass["chr1"] == pytest.approx([1.0, 1.0], abs=1e-3)
    assert at_pass["chr2"] == pytest.approx([1.0, 1.0], abs=1e-3)
    assert _chromosome_table(*args)["ratio_pass"] is None


def test_ratio_at_pass_variants_compares_x_with_the_same_sex_at_pass_variants():
    lengths = {**LENGTHS, "chrX": 1_000_000}
    c = Counters(n_samples=4, n_founders=4, n_trios=0, ab_bins=20)
    c.chrom_nonref = {"chr1": np.array([3.0, 3.0, 3.0, 3.0]), "chrX": np.array([2, 2, 1, 1])}
    c.chrom_gnomad_filtered = {"chrX": np.array([1, 0, 0, 0])}
    ped = dataclasses.replace(Pedigree.unrelated(["a", "b", "c", "d"]), sex=np.array([2, 2, 1, 1], dtype=np.int8))
    table = _chromosome_table(c, ped, lengths, GENOME, _bundle(), _ancestry(["AFR"] * 4), gnomad_status=True)
    at_pass = dict(zip(table["names"], table["ratio_pass"]))
    assert at_pass["chrX"] == pytest.approx([1 / 1.5, 2 / 1.5, 1.0, 1.0], abs=1e-3)


def test_a_bundle_without_per_contig_sums_falls_back_to_the_cohort():
    bundle = _bundle()
    bundle.sums.pop("by_contig")
    table = _chromosome_table(
        _counters({"chr1": [3.0, 3.0], "chr2": [1.0, 1.0]}), Pedigree.unrelated(["a", "b"]), LENGTHS, GENOME, bundle
    )
    assert table["reference"].startswith("ancestry-group median per chromosome")
    assert all(x == 1.0 for row in table["ratio"] for x in row)
