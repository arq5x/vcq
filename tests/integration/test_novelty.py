"""Marking a cohort's variants as in gnomAD or novel, end to end on simulated data."""

from __future__ import annotations

import csv

import numpy as np
import pytest

import vcq
from vcq.config import SIMULATED
from vcq.expectations.gnomad import build_provider
from vcq.scan.reader import iter_sites
from vcq.scan.territory import Territory

#: tiny's two 800-kb autosomes.
TERRITORY = Territory.from_regions([("chr1", 1, 800_000), ("chr2", 1, 800_000)], SIMULATED)


def _cohort_sites(vcf):
    return [s for s in iter_sites(vcf) if s is not None]


@pytest.fixture(scope="module")
def novelty(tiny, tmp_path_factory):
    """A gnomAD-style bundle holding every cohort variant at an even position.

    Those at multiples of four failed gnomAD's filters: known, not in the spectrum.
    """
    vcf = tiny["modes"]["balanced"]["vcf"]
    sites = _cohort_sites(vcf)
    rng = np.random.default_rng(2)
    panel = []
    for s in sites:
        if s.pos % 4 == 0:
            panel.append({"variant": (s.chrom, s.pos, s.ref, s.alt), "filtered": True})
        elif s.pos % 2 == 0:
            ac = int(rng.integers(1, 50))
            panel.append({"nfe": (ac, 20_000, 0), "total": (ac, 20_000, 0),
                          "variant": (s.chrom, s.pos, s.ref, s.alt)})
    out = tmp_path_factory.mktemp("novelty")
    bundle = str(out / "gnomad")
    build_provider(panel, {"nfe": 1.0}, territory=TERRITORY).save(bundle)
    return vcf, sites, bundle, out


def _expected(sites, n_samples):
    per_sample = np.zeros(n_samples, dtype=np.int64)
    listed = []
    for s in sites:
        if s.pos % 2 == 0:
            continue
        nonref = (s.gt == 1) | (s.gt == 2)
        if nonref.any():
            listed.append((s.chrom, s.pos, s.ref, s.alt, int(nonref.sum())))
        if s.chrom != "chrX":
            per_sample += nonref
    return per_sample, listed


@pytest.mark.parametrize("threads", [1, 2])
def test_novel_calls_and_sites_match_a_direct_count(novelty, tiny, threads):
    vcf, sites, bundle, out = novelty
    result = vcq.run(vcf, build="sim", bundle=bundle, threads=threads, window=200_000)
    per_sample, listed = _expected(sites, len(tiny["samples"]))
    autosome_mb = result.meta["autosome_mb"]
    observed = np.array([row["novel_per_mb"] for row in result.samples])
    assert np.allclose(observed, per_sample / autosome_mb, atol=5e-4)
    nov = result.meta["novelty"]
    assert nov["n_novel_sites"] == len(listed)
    assert nov["n_novel_calls"] == int(per_sample.sum())
    assert nov["n_known_variants"] == sum(1 for s in sites if s.pos % 2 == 0)
    assert nov["expected_per_mb"] is not None
    assert nov["excess_per_mb"] == pytest.approx(nov["observed_median_per_mb"] - nov["expected_per_mb"])

    result.write(str(out / f"run{threads}"))
    with open(out / f"run{threads}" / "novel_sites.tsv") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert [(r["chrom"], int(r["pos"]), r["ref"], r["alt"], int(r["carriers"])) for r in rows] == listed


def test_chromosome_table_splits_calls_by_gnomad_status(novelty):
    vcf, sites, bundle, _ = novelty
    result = vcq.run(vcf, build="sim", bundle=bundle, threads=2, window=200_000)
    status = result.chromosomes["gnomad_status"]
    assert set(status) == set(result.chromosomes["names"])
    for chrom, row in status.items():
        calls = {"pass": 0, "filtered": 0, "absent": 0}
        for s in sites:
            if s.chrom == chrom:
                kind = "absent" if s.pos % 2 else ("filtered" if s.pos % 4 == 0 else "pass")
                calls[kind] += int(((s.gt == 1) | (s.gt == 2)).sum())
        total = sum(calls.values())
        assert row["calls"] == total
        for kind, n in calls.items():
            assert row[kind] == pytest.approx(n / total, abs=1e-4), (chrom, kind)
    # Leaving calls at filtered and absent variants out can only lower an autosome's ratio.
    table = result.chromosomes
    for chrom, everything, at_pass in zip(table["names"], table["ratio"], table["ratio_pass"]):
        assert len(at_pass) == len(everything)
        if status[chrom]["pass"] < 1 and "X" not in chrom:
            assert all(p <= e + 1e-9 for p, e in zip(at_pass, everything)), chrom
            assert sum(at_pass) < sum(everything), chrom


def test_windows_are_compared_with_gnomad_and_split_by_status(novelty, tiny):
    from vcq.expectations.base import load_provider

    vcf, sites, bundle, _ = novelty
    result = vcq.run(vcf, build="sim", bundle=bundle, threads=2, window=200_000)
    assert result.meta["window_reference"] == "gnomAD per window"
    expected = load_provider(bundle).nonref_by_window(200_000)
    n = len(tiny["samples"])
    for row in result.windows:
        here = [s for s in sites if s.chrom == row["chrom"] and row["start"] < s.pos <= row["end"]]
        calls = {"pass": 0, "filtered": 0, "absent": 0}
        for s in here:
            kind = "absent" if s.pos % 2 else ("filtered" if s.pos % 4 == 0 else "pass")
            calls[kind] += int(((s.gt == 1) | (s.gt == 2)).sum())
        calls["all"] = sum(calls.values())
        assert row["nonref_genotypes"] == calls["all"]
        assert row["filtered"] == pytest.approx(calls["filtered"] / calls["all"], abs=1e-4)
        assert row["absent"] == pytest.approx(calls["absent"] / calls["all"], abs=1e-4)
        exp = expected[(row["chrom"].removeprefix("chr"), row["start"] // 200_000)]
        assert row["ratio"] == pytest.approx(calls["all"] / n / exp, abs=1e-3)
        assert row["ratio_pass"] == pytest.approx(calls["pass"] / n / exp, abs=1e-3)


@pytest.mark.parametrize("window, warned", [(250_000, True), (200_000, False)])
def test_a_window_gnomad_cannot_judge_is_said(novelty, window, warned):
    """gnomAD's sums come in 100 kb bins; any other size loses them, and used to do so silently."""
    import warnings

    vcf, _, bundle, _ = novelty
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        result = vcq.run(vcf, build="sim", bundle=bundle, window=window)
    assert any("is not a multiple of" in str(w.message) for w in caught) == warned
    assert result.meta["window_reference"] == ("median window" if warned else "gnomAD per window")


def test_a_bundle_without_variants_marks_nothing(tiny, tmp_path):
    result = vcq.run(tiny["modes"]["balanced"]["vcf"], build="sim", bundle=tiny["bundle"], window=200_000)
    assert result.meta["novelty"] is None
    assert result.to_dict()["novel"] == {"status": "off", "reason": "no gnomAD bundle with variant positions"}
    assert result.chromosomes["gnomad_status"] is None
    assert result.meta["window_reference"] == "median window"  # tiny's bundle keeps no per-window sums
    assert "novel_per_mb" not in result.samples[0]
    result.write(str(tmp_path / "run"))
    assert not (tmp_path / "run" / "novel_sites.tsv").exists()


@pytest.mark.skipif(__import__("shutil").which("node") is None, reason="node is not installed")
def test_every_report_tab_renders_with_novelty(novelty, tmp_path):
    import os
    import subprocess

    vcf, _, bundle, _ = novelty
    result = vcq.run(vcf, build="sim", bundle=bundle, window=200_000)
    result.write(str(tmp_path))
    root = os.path.dirname(os.path.dirname(__file__))
    template = os.path.join(os.path.dirname(vcq.__file__), "report", "template.html")
    done = subprocess.run(["node", os.path.join(root, "report_smoke.js"), template, str(tmp_path / "report.json")],
                          capture_output=True, text=True)
    assert done.returncode == 0, done.stderr


def test_novel_sites_in_difficult_regions_are_listed_after_the_main_slice(novelty, tiny, tmp_path):
    """novel_sites.tsv keeps every novel variant: the main slice's first, then the difficult regions'."""
    from vcq.scan.difficult import DifficultRegions

    vcf, sites, _, _ = novelty
    bed = tmp_path / "d.bed"
    bed.write_text("chr1\t100000\t300000\tsegdup\n")
    regions = DifficultRegions.from_beds([str(bed)], SIMULATED, with_par=False)
    panel = [
        {"nfe": (10, 20_000, 0), "total": (10, 20_000, 0), "variant": (s.chrom, s.pos, s.ref, s.alt)}
        for s in sites
        if s.pos % 2 == 0
    ]
    bundle = str(tmp_path / "split")
    build_provider(panel, {"nfe": 1.0}, territory=TERRITORY, difficult=regions).save(bundle)
    result = vcq.run(vcf, build="sim", bundle=bundle, difficult=[str(bed)], window=200_000)
    _, listed = _expected(sites, len(tiny["samples"]))
    inside = [s for s in listed if s[0] == "chr1" and 100_000 < s[1] <= 300_000]
    outside = [s for s in listed if s not in inside]
    assert inside and outside
    nov = result.meta["novelty"]
    assert nov["n_novel_sites"] == len(outside)  # the main slice's, as the rest of meta.novelty
    assert nov["n_novel_sites_difficult"] == len(inside)

    result.write(str(tmp_path / "run"))
    with open(tmp_path / "run" / "novel_sites.tsv") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    got = [(r["chrom"], int(r["pos"]), r["ref"], r["alt"], int(r["carriers"]), r["slice"]) for r in rows]
    assert got == [(*s, "main") for s in outside] + [(*s, "difficult") for s in inside]
    if __import__("shutil").which("node") is not None:
        import os
        import subprocess

        root = os.path.dirname(os.path.dirname(__file__))
        template = os.path.join(os.path.dirname(vcq.__file__), "report", "template.html")
        done = subprocess.run(
            ["node", os.path.join(root, "report_smoke.js"), template, str(tmp_path / "run" / "report.json")],
            capture_output=True,
            text=True,
            env={**os.environ, "SMOKE_SHOW": "verdicts"},
        )
        assert done.returncode == 0, done.stderr
        assert (
            f"{len(outside):,} novel variants in the rest of the analysed region are listed in novel_sites.tsv, "
            f"which also lists {len(inside):,} in difficult regions"
        ) in done.stdout


def _novel_rows(out_dir):
    with open(out_dir / "novel_sites.tsv") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return reader.fieldnames, list(reader)


def test_absent_sites_are_classified_and_summarized(novelty, tiny, tmp_path):
    from vcq.novel import CLASSES, COLUMNS

    vcf, _, bundle, _ = novelty
    result = vcq.run(vcf, build="sim", bundle=bundle, window=200_000)
    result.write(str(tmp_path / "run"))
    header, rows = _novel_rows(tmp_path / "run")
    assert header == list(COLUMNS) and len(header) == 15
    assert rows and {r["class"] for r in rows} <= set(CLASSES)
    # A version 9 bundle has occupancy on the contigs it read (not chrX here);
    # a genome has no target edges.
    read = {r["chrom"] for r in rows if r["chrom"].removeprefix("chr") in TERRITORY.intervals}
    assert read and read != {r["chrom"] for r in rows}
    for r in rows:
        assert r["gnomad_within_10bp"] in (("True", "False") if r["chrom"] in read else ("",))
        if r["chrom"] not in read:
            assert r["class"] in ("artifact-shaped", "other representation", "unexplained")
    assert all(r["target_edge_distance"] == "" for r in rows)
    assert all(int(r["hom_ref"]) + int(r["het"]) + int(r["hom_alt"]) <= len(tiny["samples"]) for r in rows)

    novel = result.to_dict()["novel"]
    assert novel["status"] == "on"
    assert novel["recurrent_min_carriers"] == max(5, -(-len(tiny["samples"]) // 100))
    assert sum(c["sites"] for c in novel["all"].values()) == result.meta["novelty"]["n_novel_sites"]
    calls = sum(c["calls_per_sample"] for c in novel["all"].values())
    n_calls = sum(int(r["carriers"]) for r in rows if r["slice"] == "main")
    assert calls == pytest.approx(n_calls / len(tiny["samples"]), abs=1e-3)
    recurrent = [r for r in rows if int(r["carriers"]) >= novel["recurrent_min_carriers"]]
    assert sum(c["sites"] for c in novel["recurrent"].values()) == len(recurrent)


def test_exome_rows_give_the_distance_to_the_nearest_target_edge(tiny_exome, tmp_path):
    from vcq.novel import target_edge_distance

    vcf = tiny_exome["modes"]["balanced"]["vcf"]
    padded = Territory.from_bed(tiny_exome["targets"], tiny_exome["padding"], SIMULATED)
    panel = [
        {"nfe": (10, 20_000, 0), "total": (10, 20_000, 0), "variant": (s.chrom, s.pos, s.ref, s.alt)}
        for s in _cohort_sites(vcf)
        if s.pos % 2 == 0
    ]
    bundle = str(tmp_path / "exome_gnomad")
    build_provider(panel, {"nfe": 1.0}, territory=padded).save(bundle)
    result = vcq.run(vcf, build="sim", bundle=bundle, assay="exome", targets=tiny_exome["targets"],
                     padding=tiny_exome["padding"])
    assert result.novel["status"] == "on"
    result.write(str(tmp_path / "run"))
    _, rows = _novel_rows(tmp_path / "run")
    assert rows
    unpadded = Territory.from_bed(tiny_exome["targets"], 0, SIMULATED)
    for r in rows:
        assert int(r["target_edge_distance"]) == target_edge_distance(r["chrom"], int(r["pos"]), unpadded)
    assert all(int(r["target_edge_distance"]) >= -tiny_exome["padding"] for r in rows)
