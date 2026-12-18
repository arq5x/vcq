"""A run sets difficult regions aside: main estimates over the territory minus them."""

from __future__ import annotations

import csv
import json

import pytest

import vcq
from vcq.config import SIMULATED, RunConfig
from vcq.expectations.empirical import build_bundle
from vcq.scan.difficult import DifficultRegions

W = 200_000
# chr1 window 1 is wholly difficult; chr2 window 0 keeps only 3,000 main bases.
BED = "chr1\t200000\t400000\tsegdup\nchr2\t0\t197000\tsegdup\n"
DIFFICULT_MB = 0.2 + 0.197


@pytest.fixture(scope="module")
def bed(tmp_path_factory):
    path = tmp_path_factory.mktemp("difficult") / "difficult.bed"
    path.write_text(BED)
    return str(path)


@pytest.fixture(scope="module")
def split_kwargs(tiny, tiny_kwargs, bed, tmp_path_factory):
    """``tiny_kwargs`` with a panel bundle that sets the same regions aside, as a split run requires."""
    regions = DifficultRegions.from_beds([bed], SIMULATED, with_par=False)
    bundle = str(tmp_path_factory.mktemp("difficult_bundle") / "bundle.json")
    build_bundle(tiny["panel"], RunConfig(genome=SIMULATED, difficult=regions)).save(bundle)
    return {**tiny_kwargs, "bundle": bundle}


@pytest.fixture(scope="module")
def split(tiny, split_kwargs, bed):
    return vcq.run(tiny["modes"]["balanced"]["vcf"], difficult=[bed], **split_kwargs)


@pytest.fixture(scope="module")
def plain(tiny, tiny_kwargs):
    return vcq.run(tiny["modes"]["balanced"]["vcf"], **tiny_kwargs)


def _in_bed(chrom: str, pos: int) -> bool:
    return (chrom == "chr1" and 200_000 < pos <= 400_000) or (chrom == "chr2" and pos <= 197_000)


def test_main_rates_divide_by_main_bases(split, plain, bed):
    assert split.meta["difficult"]["status"] == "on"
    assert split.meta["difficult"]["sources"] == [bed]
    whole = plain.meta["autosome_mb"]
    assert split.meta["autosome_mb"] == pytest.approx(whole - DIFFICULT_MB)
    assert split.meta["territory"]["main_autosome_mb"] == pytest.approx(whole - DIFFICULT_MB)
    assert split.meta["territory"]["difficult_autosome_mb"] == pytest.approx(DIFFICULT_MB)
    for row in split.samples:
        rate = (row["het"] + row["hom_alt"]) / split.meta["autosome_mb"]
        assert row["nonref_per_mb"] == pytest.approx(rate, abs=0.006)
    # The difficult calls left the main counts.
    assert sum(r["het"] for r in split.samples) < sum(r["het"] for r in plain.samples)


def test_split_off_matches_todays_numbers(tiny, tiny_kwargs, bed, plain):
    off = vcq.run(tiny["modes"]["balanced"]["vcf"], difficult=[bed], split=False, **tiny_kwargs)
    assert off.meta["difficult"] == {"status": "off: disabled by user"}
    assert plain.meta["difficult"] == {"status": "off: no difficult regions for this build"}
    for key in ("estimates", "samples", "chromosomes", "windows"):
        assert json.dumps(off.to_dict()[key], sort_keys=True) == json.dumps(plain.to_dict()[key], sort_keys=True)
    assert off.meta["autosome_mb"] == plain.meta["autosome_mb"]
    assert "main_autosome_mb" not in off.meta["territory"]


def test_window_inside_a_difficult_region_is_left_out(split, plain):
    starts = {(r["chrom"], r["start"]) for r in split.windows}
    assert ("chr1", W) in {(r["chrom"], r["start"]) for r in plain.windows}
    assert ("chr1", W) not in starts  # wholly difficult
    assert ("chr2", 0) not in starts  # 3,000 main bases, under the 5,000 needed
    rows = {(r["chrom"], r["start"]): r for r in split.windows}
    assert rows[("chr1", 0)]["main_bp"] == W
    assert all("main_bp" not in r for r in plain.windows)


def test_controls_in_difficult_regions_are_set_aside(tiny, split, plain):
    with open(tiny["controls"]) as fh:
        controls = list(csv.DictReader(fh, delimiter="\t"))
    inside = [i for i, r in enumerate(controls) if _in_bed(r["chrom"], int(r["pos"]))]
    assert inside
    est = next(e for e in split.estimates if e.estimator == "controls")
    before = next(e for e in plain.estimates if e.estimator == "controls")
    table = est.details["table"]
    assert {table[i]["status"] for i in inside} == {"difficult region"}
    assert sum(r["status"] == "difficult region" for r in table) == len(inside)
    assert est.details["n_difficult"] == len(inside)
    detected = sum(before.details["table"][i]["status"].startswith("detected") for i in inside)
    assert est.details["difficult_recall"] == pytest.approx(detected / len(inside))
    assert est.n == before.n - len(inside)
    assert before.details["n_difficult"] == 0 and before.details["difficult_recall"] is None


def test_chroms_run_scans_the_regions_on_its_contigs(tiny, split_kwargs, bed):
    r = vcq.run(tiny["modes"]["balanced"]["vcf"], difficult=[bed], chroms=["chr1"], **split_kwargs)
    assert [x["bp"] for x in r.meta["difficult"]["regions"]] == [200_000]
    assert r.meta["territory"]["difficult_autosome_mb"] == pytest.approx(0.2)
    assert r.meta["autosome_mb"] == pytest.approx(0.6)


def test_sampled_run_subtracts_difficult_bases(tiny, tiny_kwargs, split_kwargs, bed):
    sampled = dict(mode="quick", windows=100, seed=1)
    plain = vcq.run(tiny["modes"]["balanced"]["vcf"], **sampled, **tiny_kwargs)
    split = vcq.run(tiny["modes"]["balanced"]["vcf"], difficult=[bed], **sampled, **split_kwargs)
    difficult_mb = split.meta["territory"]["difficult_autosome_mb"]
    assert difficult_mb == pytest.approx(DIFFICULT_MB)  # every window of the tiny genome is sampled
    assert split.meta["autosome_mb"] == pytest.approx(plain.meta["autosome_mb"] - difficult_mb)
    assert ("chr1", W) not in {(w["chrom"], w["start"]) for w in split.windows}


def test_off_status_when_split_is_off(tiny, tiny_kwargs, bed, plain, tmp_path):
    off = vcq.run(tiny["modes"]["balanced"]["vcf"], difficult=[bed], split=False, **tiny_kwargs)
    assert off.difficult == {"status": "off: disabled by user"}
    assert plain.difficult == {"status": "off: no difficult regions for this build"}
    assert off.to_dict()["difficult"] == off.difficult
    off.write(str(tmp_path))
    assert not list(tmp_path.glob("difficult_*.tsv"))


def test_difficult_table_against_the_main_slice(split):
    table = split.difficult
    assert table["status"] == "on" and table["reference"] == "main slice"  # an empirical bundle
    main, segdup = table["rows"]
    assert main["key"] == "main" and segdup["key"] == "segdup"
    assert main["mb"] == pytest.approx(split.meta["autosome_mb"])
    assert segdup["mb"] == pytest.approx(DIFFICULT_MB)
    assert split.meta["difficult"]["regions"][0]["mb"] == segdup["mb"]
    # The simulator spreads calls evenly, so the set-aside region reads like the main slice.
    assert segdup["ratio"] == pytest.approx(1.0, abs=0.15)
    assert segdup["expected_per_person_per_mb"] is None
    assert 1.5 < segdup["titv"] < 3 and 1.5 < main["titv"] < 3
    spans = sorted((i["chrom"], i["start"], i["end"]) for i in table["intervals"]["segdup"])
    assert spans == [("chr1", 200_000, 400_000), ("chr2", 0, 197_000)]
    assert [b["start"] for b in table["bins"]["segdup"]] == [200_000, 300_000, 0, 100_000]
    assert len(table["samples"]["segdup"]["ratio"]) == len(split.samples)


def test_exports_are_written(split, tmp_path):
    split.write(str(tmp_path))
    with open(tmp_path / "difficult_regions.tsv") as fh:
        regions = list(csv.DictReader(fh, delimiter="\t"))
    assert [r["key"] for r in regions] == ["main", "segdup"]
    with open(tmp_path / "difficult_intervals.tsv") as fh:
        intervals = list(csv.DictReader(fh, delimiter="\t"))
    assert {r["key"] for r in intervals} == {"segdup"} and len(intervals) == 2
    with open(tmp_path / "difficult_samples.tsv") as fh:
        samples = list(csv.DictReader(fh, delimiter="\t"))
    assert len(samples) == len(split.samples)
    assert set(samples[0]) == {"sample", "key", "calls_per_mb", "ratio"}
    saved = json.load(open(tmp_path / "report.json"))
    assert saved["difficult"]["rows"][1]["key"] == "segdup"
