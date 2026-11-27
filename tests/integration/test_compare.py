"""Comparing callsets: the paired bootstrap end to end on tiny simulated data."""

from __future__ import annotations

import json
import os
from dataclasses import replace

import numpy as np
import pytest

import vcq
from vcq.cli import main
from vcq.config import BUILDS, RunConfig
from vcq.expectations.empirical import build_bundle
from vcq.results import Comparison
from vcq.scan import reader, scan
from vcq.scan.sketch import Pedigree
from vcq.scoring.compare import bootstrap, interval, pairing_problem, replicate
from vcq.simulate import simulate

MODES = {"good": {"fp_per_mb": 4.0, "fn": 0.04}, "worse": {"fp_per_mb": 20.0, "fn": 0.10}}


@pytest.fixture(scope="module")
def pair(tmp_path_factory):
    """Two callsets of the same simulated samples, and the kwargs to assess them."""
    out = tmp_path_factory.mktemp("pair")
    manifest = simulate(
        str(out),
        n_unrelated=30,
        n_families=8,
        n_panel=80,
        n_autosomes=2,
        chrom_length=800_000,
        n_controls=60,
        seed=5,
        modes=MODES,
    )
    bundle = str(out / "bundle.json")
    build_bundle(manifest["panel"], RunConfig(genome=BUILDS["sim"])).save(bundle)
    kwargs = dict(build="sim", pedigree=manifest["ped"], controls=manifest["controls"], bundle=bundle, window=200_000)
    return manifest, kwargs


@pytest.fixture(scope="module")
def comparison(pair):
    manifest, kwargs = pair
    vcfs = {label: manifest["modes"][label]["vcf"] for label in MODES}
    return vcq.compare(vcfs, replicates=40, seed=3, **kwargs)


def test_blocked_scan_matches_the_plain_scan(pair):
    manifest, _ = pair
    path = manifest["modes"]["good"]["vcf"]
    ped = Pedigree.unrelated(reader.sample_names(path))
    cfg = RunConfig(genome=BUILDS["sim"], window=200_000)
    plain = scan(path, ped, cfg).counters
    blocked = scan(path, ped, cfg, block_size=400_000)
    assert blocked.blocks and len(blocked.blocks) > 1
    assert blocked.counters.n_sites == plain.n_sites
    assert np.array_equal(blocked.counters.het, plain.het)
    assert np.array_equal(blocked.counters.x_het, plain.x_het)


def test_compare_keeps_blocks_whose_lengths_sum_to_the_scanned_length(comparison):
    for result in comparison.results:
        inp = result._extra["bootstrap"]
        assert sum(v[0] for v in inp.block_mb.values()) == pytest.approx(result.meta["autosome_mb"])
        assert sum(v[1] for v in inp.block_mb.values()) == pytest.approx(result.meta["x_mb"])


def test_replicate_skips_estimators_that_are_not_pooled(comparison, monkeypatch):
    """An estimate left out of the score cannot move the score difference, so it is not refitted."""
    from vcq.estimators.spectrum import SpectrumFit

    calls = []
    monkeypatch.setattr(SpectrumFit, "estimate", lambda self, ctx: calls.append(1) or [])
    for result in comparison.results:
        assert not any(e.pooled for e in result.estimates if e.estimator == "spectrum")
        inp = result._extra["bootstrap"]
        value, _, _ = replicate(inp, np.arange(len(inp.pedigree.samples)), dict.fromkeys(inp.blocks, 1))
        assert value == pytest.approx(result.score.value)
    assert calls == []


def test_replicate_of_the_full_data_reproduces_the_score(comparison):
    for result in comparison.results:
        inp = result._extra["bootstrap"]
        everything = dict.fromkeys(inp.blocks, 1)
        value, precision, sensitivity = replicate(inp, np.arange(len(inp.pedigree.samples)), everything)
        assert value == pytest.approx(result.score.value)
        assert precision == pytest.approx(result.score.precision[0])
        assert sensitivity == pytest.approx(result.score.sensitivity[0])


def test_paired_difference_has_components_and_brackets_the_point(comparison):
    d = comparison.difference("good", "worse")
    assert d["method"] == "paired_bootstrap" and d["reason"] is None
    assert d["difference"] == pytest.approx(comparison["good"].score.value - comparison["worse"].score.value)
    assert d["low"] <= d["difference"] <= d["high"]
    assert d["precision"]["low"] <= d["precision"]["difference"] <= d["precision"]["high"]
    assert d["replicates"] == 40 and d["seed"] == 3 and d["failed"] < 20


def test_identical_callsets_differ_by_exactly_zero(pair):
    manifest, kwargs = pair
    path = manifest["modes"]["good"]["vcf"]
    d = vcq.compare({"a": path, "b": path}, replicates=20, **kwargs).difference("a", "b")
    assert d["method"] == "paired_bootstrap"
    assert d["difference"] == 0 and d["low"] == 0 and d["high"] == 0


def test_the_seed_controls_the_bootstrap(comparison):
    again = Comparison(comparison.results, replicates=40, seed=3).difference("good", "worse")
    other = Comparison(comparison.results, replicates=40, seed=4).difference("good", "worse")
    first = comparison.difference("good", "worse")
    assert (again["low"], again["high"]) == (first["low"], first["high"])
    assert (other["low"], other["high"]) != (first["low"], first["high"])


def test_falls_back_to_unpaired_when_samples_differ(comparison):
    good, worse = comparison["good"], comparison["worse"]
    inp = worse._extra["bootstrap"]
    renamed = replace(inp.pedigree, samples=tuple(f"other{i}" for i in range(len(inp.pedigree.samples))))
    stranger = replace(worse, _extra={"bootstrap": replace(inp, pedigree=renamed)})
    assert pairing_problem(good._extra["bootstrap"], stranger._extra["bootstrap"]) is not None
    d = Comparison([good, stranger], replicates=10).difference("good", "worse")
    assert d["method"] == "unpaired"
    assert "same samples" in d["reason"]
    assert d["low"] < d["difference"] < d["high"]


def test_runs_without_blocks_fall_back_to_unpaired(pair):
    manifest, kwargs = pair
    runs = [vcq.run(manifest["modes"][label]["vcf"], label=label, **kwargs) for label in MODES]
    d = Comparison(runs).difference("good", "worse")
    assert d["method"] == "unpaired" and "per-block" in d["reason"]


def test_paired_interval_is_narrower_than_an_independent_bootstrap(comparison):
    a, b = (comparison[k]._extra["bootstrap"] for k in MODES)
    paired = bootstrap(a, b, replicates=40, seed=3)
    independent = bootstrap(a, b, replicates=40, seed=3, paired=False)
    assert np.ptp(interval(paired.score)) < np.ptp(interval(independent.score))


def test_units_are_recorded_and_validated(comparison):
    assert comparison.difference("good", "worse")["units"] == "both"
    a, b = (comparison[k]._extra["bootstrap"] for k in MODES)
    with pytest.raises(ValueError):
        bootstrap(a, b, replicates=2, units="sites")


def test_write_and_summary_name_the_method(comparison, tmp_path):
    comparison.write(str(tmp_path))
    with open(tmp_path / "comparison.json") as handle:
        data = json.load(handle)
    assert data["schema_version"] == 1 and data["seed"] == 3
    assert [d["method"] for d in data["differences"]] == ["paired_bootstrap"]
    assert "paired bootstrap, 40 replicates, seed 3" in comparison.summary()


def test_cli_compare_passes_seed_and_replicates(pair, tmp_path, capsys):
    manifest, kwargs = pair
    out = str(tmp_path / "cmp")
    code = main(
        [
            "compare",
            manifest["modes"]["good"]["vcf"],
            manifest["modes"]["worse"]["vcf"],
            "--labels",
            "good,worse",
            "--build",
            "sim",
            "--ped",
            kwargs["pedigree"],
            "--controls",
            kwargs["controls"],
            "--bundle",
            kwargs["bundle"],
            "--window",
            "200000",
            "--replicates",
            "15",
            "--seed",
            "9",
            "--out",
            out,
        ]
    )
    assert code == 0
    with open(os.path.join(out, "comparison.json")) as handle:
        d = json.load(handle)["differences"][0]
    assert d["method"] == "paired_bootstrap" and d["replicates"] == 15 and d["seed"] == 9
    assert "score differences" in capsys.readouterr().out


def test_replicate_on_merged_input_ignores_the_unknown_reading(tiny, tiny_kwargs):
    """A full-data replicate reproduces the hom-ref score even beside an "unknown" reading."""
    merged = tiny["modes"]["balanced"]["merged_vcf"]
    c = vcq.compare({"a": merged, "b": merged}, replicates=5, seed=1, input_type="merged", **tiny_kwargs)
    result = c["a"]
    inp = result._extra["bootstrap"]
    tx = next(e for e in inp.estimates if e.estimator == "transmission")
    # The simulated merge leaves the unknown reading without data, so add one
    # far from the hom-ref value; it must not move the replicate.
    unknown = replace(tx, missing_as="unknown", value=tx.value * 0.5, low=tx.low * 0.5, high=tx.high * 0.5)
    inp = replace(inp, estimates=[*inp.estimates, unknown])
    everything = dict.fromkeys(inp.blocks, 1)
    value, _, sensitivity = replicate(inp, np.arange(len(inp.pedigree.samples)), everything)
    assert value == pytest.approx(result.score.value)
    assert sensitivity == pytest.approx(result.score.sensitivity[0])
    assert c.difference("a", "b")["method"] == "paired_bootstrap"


def test_compare_with_chroms_sizes_blocks_from_those_contigs(pair):
    manifest, kwargs = pair
    vcfs = {label: manifest["modes"][label]["vcf"] for label in MODES}
    c = vcq.compare(vcfs, replicates=10, seed=2, chroms=["chr1"], **kwargs)
    for r in c.results:
        assert r.meta["chroms"] == ["chr1"]
        blocks = r._extra["bootstrap"].blocks
        assert {k[0] for k in blocks if k[1] >= 0} == {"chr1"}
        assert len([k for k in blocks if k[1] >= 0]) > 1
    assert c.difference("good", "worse")["method"] == "paired_bootstrap"
