"""``simulate --assay exome`` and the genome simulation's byte identity."""

from __future__ import annotations

import glob
import gzip
import hashlib
import os

import numpy as np
import pytest

import vcq
from vcq.config import SIMULATED
from vcq.scan.territory import Territory
from vcq.simulate import simulate

BASELINE = os.path.join(
    os.path.dirname(__file__), "..", "..", ".superpowers", "sdd",
    "2026-11-25-assay-exome-genome", "baseline", "sim.md5",
)


def _md5s(directory):
    out = []
    for path in sorted(glob.glob(os.path.join(directory, "*.vcf.gz"))):
        with gzip.open(path, "rb") as fh:
            out.append(hashlib.md5(fh.read()).hexdigest())
    return out


def test_genome_simulation_is_byte_identical(tmp_path):
    kwargs = dict(seed=3, n_unrelated=12, n_families=3, n_panel=20, n_autosomes=2,
                  chrom_length=300_000, n_controls=20)
    simulate(str(tmp_path / "a"), **kwargs)
    simulate(str(tmp_path / "b"), assay="genome", **kwargs)
    assert _md5s(tmp_path / "a") == _md5s(tmp_path / "b")
    assert not (tmp_path / "a" / "targets.bed").exists()


@pytest.mark.slow
def test_genome_simulation_matches_recorded_baseline(tmp_path):
    """The CLI defaults with seed 3, against md5s recorded before the exome work."""
    if not os.path.exists(BASELINE):
        pytest.skip("no recorded baseline")
    simulate(str(tmp_path), seed=3)
    with open(BASELINE) as fh:
        assert _md5s(tmp_path) == fh.read().split()


def _bed(manifest):
    rows = [line.split("\t") for line in open(manifest["targets"]).read().splitlines()]
    return [(r[0], int(r[1]), int(r[2])) for r in rows]


def test_exome_simulation_writes_targets(tiny_exome):
    bed = _bed(tiny_exome)
    for chrom in ("chr1", "chr2", "chrX"):
        bp = sum(e - s for c, s, e in bed if c == chrom)
        assert abs(bp - 0.04 * 8_000_000) < 0.2 * 0.04 * 8_000_000, chrom

    territory = Territory.from_bed(tiny_exome["targets"], tiny_exome["padding"], SIMULATED)
    import pysam

    with pysam.VariantFile(tiny_exome["panel"]) as fh:
        assert all(territory.contains(r.chrom, r.pos) for r in fh)  # panel: on target only

    # Off-target errors are planted at 0.02 * fp_per_mb per off-target Mb per
    # sample (so, at 4% targets, not a negligible share of the error records).
    info = tiny_exome["modes"]["balanced"]
    off_mb = 3 * 8.0 - territory.autosome_mb - territory.x_mb
    planned = 0.02 * 8.0 * off_mb * len(tiny_exome["samples"])
    assert 0.6 * planned < info["n_off_target_errors"] < 1.2 * planned


def test_exome_like_genome_run_warns(tiny_exome):
    path = tiny_exome["modes"]["balanced"]["vcf"]
    with pytest.warns(UserWarning, match="as in an exome"):
        result = vcq.run(path, build="sim", peddy=False)
    assert result.meta["kb_occupancy"] < 0.25


def test_exome_truth_is_per_target_mb(tiny_exome):
    info = tiny_exome["modes"]["balanced"]
    territory = Territory.from_bed(tiny_exome["targets"], tiny_exome["padding"], SIMULATED)
    assert info["target_autosome_mb"] == pytest.approx(territory.autosome_mb)
    assert info["assay"] == "exome"
    # The planted rate is 8 per sample per target Mb; the truth divides by target Mb.
    assert info["fp_per_mb"] == pytest.approx(8.0, rel=0.25)
    assert np.isfinite(info["sensitivity"])
