"""``simulate --assay exome`` and the genome simulation's byte identity."""

from __future__ import annotations

import glob
import gzip
import hashlib
import os

import numpy as np
import pytest

import vcq
from vcq.config import SIMULATED, UsageError
from vcq.scan.territory import Territory
from vcq.simulate import simulate

BASELINE = os.path.join(os.path.dirname(__file__), "..", "data", "sim_seed3_genome.md5")


def _md5s(directory):
    out = []
    for path in sorted(glob.glob(os.path.join(directory, "*.vcf.gz"))):
        with gzip.open(path, "rb") as fh:
            out.append(hashlib.md5(fh.read()).hexdigest())
    return out


def test_explicit_genome_assay_is_the_default(tmp_path):
    kwargs = dict(seed=3, n_unrelated=12, n_families=3, n_panel=20, n_autosomes=2,
                  chrom_length=300_000, n_controls=20)
    simulate(str(tmp_path / "a"), **kwargs)
    simulate(str(tmp_path / "b"), assay="genome", **kwargs)
    assert _md5s(tmp_path / "a") == _md5s(tmp_path / "b")
    assert not (tmp_path / "a" / "targets.bed").exists()


@pytest.mark.slow
def test_genome_simulation_matches_recorded_baseline(tmp_path):
    """The CLI defaults with seed 3, against md5s recorded before the exome work."""
    simulate(str(tmp_path), seed=3)
    with open(BASELINE) as fh:
        rows = [line.split() for line in fh if line.strip() and not line.startswith("#")]
    names = [os.path.basename(p) for p in sorted(glob.glob(os.path.join(tmp_path, "*.vcf.gz")))]
    assert names == [name for _, name in rows]
    assert _md5s(tmp_path) == [md5 for md5, _ in rows]


def _bed(manifest):
    rows = [line.split("\t") for line in open(manifest["targets"]).read().splitlines()]
    return [(r[0], int(r[1]), int(r[2])) for r in rows]


def test_exome_simulation_writes_targets(tiny_exome):
    bed = _bed(tiny_exome)
    for chrom in ("chr1", "chr2", "chrX"):
        bp = sum(e - s for c, s, e in bed if c == chrom)
        assert abs(bp - 0.04 * 12_000_000) < 0.2 * 0.04 * 12_000_000, chrom

    territory = Territory.from_bed(tiny_exome["targets"], tiny_exome["padding"], SIMULATED)
    import pysam

    with pysam.VariantFile(tiny_exome["panel"]) as fh:
        assert all(territory.contains(r.chrom, r.pos) for r in fh)  # panel: on target only

    # Count every VCF record. Records inside the padded territory are kept
    # true sites plus planted errors; records outside it are kept off-target
    # true sites plus off-target errors. The truth JSON records each planted
    # count, so equality here shows no error was placed anywhere else.
    info = tiny_exome["modes"]["balanced"]
    inside = outside = 0
    with pysam.VariantFile(info["vcf"]) as fh:
        for rec in fh:
            assert rec.pos <= 12_000_000
            if territory.contains(rec.chrom, rec.pos):
                inside += 1
            else:
                outside += 1
    assert inside == info["n_on_target_true_rows"] + info["n_fp_sites"]
    assert outside == info["n_off_target_true_rows"] + info["n_off_target_errors"]
    assert 0 < outside / (inside + outside) < 0.10


def test_exome_controls_mostly_on_target(tiny_exome):
    territory = Territory.from_bed(tiny_exome["targets"], tiny_exome["padding"], SIMULATED)
    rows = [line.split("\t") for line in open(tiny_exome["controls"]).read().splitlines()[1:]]
    inside = [territory.contains(r[1], int(r[2])) for r in rows]
    assert sum(inside) / len(rows) >= 0.8
    assert not all(inside)


def test_target_fraction_is_validated(tmp_path):
    with pytest.raises(UsageError):
        simulate(str(tmp_path), assay="exome", target_fraction=0.0)


def test_exome_like_genome_run_warns(tiny_exome):
    path = tiny_exome["modes"]["balanced"]["vcf"]
    with pytest.warns(UserWarning, match="as in an exome"):
        result = vcq.run(path, build="sim", peddy=False)
    assert result.meta["kb_occupancy"] < 0.25  # genome run: the bin occupancy is meaningful


def test_exome_truth_is_per_target_mb(tiny_exome):
    info = tiny_exome["modes"]["balanced"]
    territory = Territory.from_bed(tiny_exome["targets"], tiny_exome["padding"], SIMULATED)
    assert info["target_autosome_mb"] == pytest.approx(territory.autosome_mb)
    assert info["assay"] == "exome"
    # The planted rate is 8 per sample per target Mb; the truth divides by target Mb.
    assert info["fp_per_mb"] == pytest.approx(8.0, rel=0.25)
    assert np.isfinite(info["sensitivity"])


def test_compare_on_an_exome(tiny_exome):
    """Two callsets (the same file under two labels) bootstrap over target Mb."""
    path = tiny_exome["modes"]["balanced"]["vcf"]
    result = vcq.compare(
        {"a": path, "b": path}, replicates=10, seed=1, build="sim", peddy=False,
        pedigree=tiny_exome["ped"], controls=tiny_exome["controls"], bundle=tiny_exome["bundle"],
        assay="exome", targets=tiny_exome["targets"], padding=tiny_exome["padding"], window=200_000,
    )
    for run in result.results:
        assert run.meta["assay"] == "exome"
        inp = run._extra["bootstrap"]
        assert sum(v[0] for v in inp.block_mb.values()) == pytest.approx(run.meta["autosome_mb"])
    d = result.difference("a", "b")
    assert d["method"] == "paired_bootstrap" and d["difference"] == 0
