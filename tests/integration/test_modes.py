"""Compute modes: sketch, quick, full."""

from __future__ import annotations

import math  # noqa: F401  (used by later-task tests)

import pytest

import vcq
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


def test_sketch_mode_has_tables_but_no_score(tiny):
    r = vcq.run(tiny["modes"]["balanced"]["vcf"], build="sim", mode="sketch", window=200_000)
    assert r.score is None
    assert r.estimates == []
    assert len(r.samples) == r.meta["n_samples"]
    assert r.meta["mode"] == "sketch"


def test_quick_mode_is_deterministic_and_records_sampling(tiny):
    kw = dict(build="sim", mode="quick", windows=3, seed=5, window=200_000)
    a = vcq.run(tiny["modes"]["balanced"]["vcf"], **kw)
    b = vcq.run(tiny["modes"]["balanced"]["vcf"], **kw)
    assert a.meta["windows_scanned"] == b.meta["windows_scanned"] == 3
    assert a.meta["mode"] == "quick" and 0 < a.meta["sampled_fraction"] <= 1
    assert a.meta["scanned_mb"] == pytest.approx(b.meta["scanned_mb"])


def test_quick_estimate_is_near_full_but_wider(tiny, tiny_kwargs):
    full = vcq.run(tiny["modes"]["balanced"]["vcf"], **tiny_kwargs)
    quick = vcq.run(tiny["modes"]["balanced"]["vcf"], mode="quick", windows=6, seed=1, **tiny_kwargs)
    ti_full = next(e for e in full.estimates if e.estimator == "titv")
    ti_quick = next(e for e in quick.estimates if e.estimator == "titv")
    assert ti_quick.value == pytest.approx(ti_full.value, rel=0.6)
    assert (ti_quick.high - ti_quick.low) >= (ti_full.high - ti_full.low)
    if quick.score is not None:
        assert quick.score.sampled is True


def test_cli_quick_mode_runs_and_prints_sampling(tiny, tmp_path, capsys):
    from vcq.cli import main

    out = str(tmp_path / "q")
    code = main(["run", tiny["modes"]["balanced"]["vcf"], "--build", "sim",
                 "--mode", "quick", "--windows", "4", "--seed", "2",
                 "--window", "200000", "--out", out])
    assert code == 0
    printed = capsys.readouterr().out
    assert "quick" in printed
