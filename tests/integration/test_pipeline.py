"""Integration tests: the pipeline end to end on a tiny simulated dataset."""

from __future__ import annotations

import json
import math
import os

import numpy as np
import pytest

import vcq
from vcq import headline
from vcq.cli import main
from vcq.config import BUILDS, RunConfig
from vcq.results import SCHEMA_VERSION
from vcq.scan import reader, scan
from vcq.scan.sketch import Pedigree, infer_sex


@pytest.fixture(scope="module")
def result(tiny, tiny_kwargs):
    mode = tiny["modes"]["balanced"]
    return vcq.run(mode["vcf"], truth=mode["truth"], **tiny_kwargs)


def test_every_estimator_runs_with_full_inputs(result):
    names = {e.estimator for e in result.estimates}
    assert names == {
        "hemizygous", "allele_fraction", "titv", "rarefaction", "spectrum", "sharing", "transmission", "controls",
    }
    assert result.skipped == []


def test_estimates_are_well_formed(result):
    for e in result.estimates:
        assert e.low <= e.value <= e.high, e.estimator
        assert e.value >= 0 and e.n > 0 and e.note
        if e.quantity is vcq.Quantity.SENSITIVITY:
            assert 0 <= e.value <= 1


def test_vcf_only_run_skips_with_reasons(tiny):
    r = vcq.run(tiny["modes"]["balanced"]["vcf"], build="sim")
    skipped = {s.estimator: s.reason for s in r.skipped}
    assert set(skipped) == {"rarefaction", "spectrum", "sharing", "transmission", "controls"}
    assert all(skipped.values())


def test_parallel_scan_equals_serial(tiny):
    path = tiny["modes"]["balanced"]["vcf"]
    ped = Pedigree.from_ped(tiny["ped"], reader.sample_names(path))
    serial = scan(path, ped, RunConfig(genome=BUILDS["sim"], threads=1)).counters
    parallel = scan(path, ped, RunConfig(genome=BUILDS["sim"], threads=2)).counters
    assert np.array_equal(serial.het, parallel.het)
    assert np.array_equal(serial.total_carrier_hist(), parallel.total_carrier_hist())
    assert np.array_equal(serial.common_ab, parallel.common_ab)
    assert np.array_equal(serial.rare_tx, parallel.rare_tx)
    assert serial.n_sites == parallel.n_sites


def test_parallel_scan_equals_serial_with_difficult_regions(tiny):
    from vcq.scan.difficult import DifficultRegions, Region
    from vcq.scan.territory import Territory

    sim = BUILDS["sim"]
    segdup = Territory.from_regions([("chr1", 100_000, 300_000), ("chr2", 1, 50_000), ("chrX", 200_000, 400_000)], sim)
    locus = Territory.from_regions([("chr1", 250_000, 350_000)], sim)
    regions = DifficultRegions(
        sim, (Region("segdup", "segdup", "segdup", segdup), Region("locus:A", "locus", "A", locus)), ("test",)
    )
    path = tiny["modes"]["balanced"]["vcf"]
    ped = Pedigree.from_ped(tiny["ped"], reader.sample_names(path))
    plain = scan(path, ped, RunConfig(genome=sim, threads=1))
    serial = scan(path, ped, RunConfig(genome=sim, threads=1, difficult=regions))
    parallel = scan(path, ped, RunConfig(genome=sim, threads=2, difficult=regions))
    assert plain.difficult is None and plain.tallies is None
    assert serial.difficult.n_sites > 0 and serial.counters.n_sites > 0
    assert serial.counters.n_sites + serial.difficult.n_sites == plain.counters.n_sites
    assert np.array_equal(serial.counters.het + serial.difficult.het, plain.counters.het)
    for name in ("het", "x_het", "rare_tx"):
        assert np.array_equal(getattr(serial.difficult, name), getattr(parallel.difficult, name)), name
    assert np.array_equal(serial.counters.het, parallel.counters.het)
    for name in ("nonref", "het", "homalt", "ti_tv", "het_ab"):
        assert np.array_equal(getattr(serial.tallies, name), getattr(parallel.tallies, name)), name
    assert serial.tallies.intervals.keys() == parallel.tallies.intervals.keys()
    assert all(np.array_equal(v, parallel.tallies.bins[k]) for k, v in serial.tallies.bins.items())
    assert serial.tallies.bins.keys() == parallel.tallies.bins.keys()


def test_sex_is_inferred_without_a_pedigree(tiny):
    path = tiny["modes"]["balanced"]["vcf"]
    samples = reader.sample_names(path)
    truth = Pedigree.from_ped(tiny["ped"], samples).sex
    counters = scan(path, Pedigree.unrelated(samples), RunConfig(genome=BUILDS["sim"])).counters
    inferred = infer_sex(counters.x_het, counters.x_homalt, np.zeros(len(samples), dtype=np.int8))
    assert np.array_equal(inferred, truth)


def test_outputs_are_written_and_report_is_self_contained(result, tmp_path):
    result.write(str(tmp_path))
    for name in ("vcq.html", "report.json", "estimates.tsv", "samples.tsv", "regions.bed", "controls.tsv"):
        assert os.path.exists(tmp_path / name), name
    saved = json.load(open(tmp_path / "report.json"))
    assert saved["schema_version"] == SCHEMA_VERSION == 25
    assert {"estimates", "skipped", "samples", "chromosomes", "windows", "meta", "fit",
            "pedigree_check", "input", "headline"} <= set(saved)
    assert {"precision", "recall", "spectrum", "not_measured", "cohort", "red_flags"} == set(saved["headline"])
    # No summary score (decision 0021).
    assert not {"score", "pooled"} & set(saved) and "score_version" not in saved["meta"]
    assert all("pooled" not in e for e in saved["estimates"])
    html = (tmp_path / "vcq.html").read_text()
    assert "Plotly" in html and '"label": "balanced"' in html
    assert "http://" not in html.split("<script>")[0]  # no remote assets in the page shell


def test_pedigree_check_skips_on_simulated_build(result, tmp_path):
    # peddy's site lists are human-only, so the simulated build skips the
    # check and trusts the pedigree as given.
    check = result.pedigree_check
    assert check["status"] == "skipped" and "'sim'" in check["reason"]
    assert check["excluded_trios"] == [] and result.meta["n_trios"] == result.meta["n_trios_listed"] > 0
    result.to_json(str(tmp_path / "r.json"))
    assert json.load(open(tmp_path / "r.json"))["pedigree_check"]["status"] == "skipped"


def test_report_rebuilds_from_saved_json(result, tmp_path):
    from vcq.report import build_html

    result.to_json(str(tmp_path / "r.json"))
    html = build_html([json.load(open(tmp_path / "r.json"))])
    assert '"estimator": "hemizygous"' in html


def test_controls_table_classifies_every_control(result):
    controls = next(e for e in result.estimates if e.estimator == "controls")
    table = controls.details["table"]
    assert len(table) == 60
    assert sum(controls.details["status_counts"].values()) == 60
    assert {r["status"] for r in table} <= {
        "detected", "detected, genotype differs", "called reference", "site absent", "no-call"}


def test_run_without_contig_lengths_has_finite_densities(tmp_path):
    """A header that declares no contig length must not yield inf densities.

    FreeBayes and many merged VCFs write ``##contig=<ID=chr22>`` with no
    ``length=``. The per-Mb denominator then has to fall back to the build's
    reference length instead of dividing by zero.
    """
    vcf = tmp_path / "nolen.vcf"
    samples = ["S1", "S2", "S3"]
    lines = [
        "##fileformat=VCFv4.2",
        "##contig=<ID=chr22>",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples),
    ]
    for i, pos in enumerate(range(16_000_000, 16_000_050)):
        ref, alt = ("A", "G") if i % 2 else ("C", "T")
        gts = ["0/1", "0/0", "1/1"] if i % 3 else ["0/0", "0/1", "0/0"]
        lines.append(f"chr22\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\t.\tGT\t" + "\t".join(gts))
    vcf.write_text("\n".join(lines) + "\n")

    r = vcq.run(str(vcf), build="GRCh38")
    assert r.meta["autosome_mb"] > 0
    assert math.isfinite(r.meta["calls_per_mb"])
    for row in r.samples:
        assert math.isfinite(row["nonref_per_mb"]), row["sample"]
    # The per-chromosome view also falls back to the build's length, so the
    # scanned contig still appears instead of vanishing from the report.
    assert "chr22" in r.chromosomes["names"]


def test_bundle_denominator_uses_only_scanned_contigs(tmp_path):
    """build_bundle must normalize by scanned length too, like a run does."""
    from vcq.config import BUILDS, RunConfig
    from vcq.expectations.empirical import build_bundle

    vcf = tmp_path / "panel.vcf"
    samples = ["P1", "P2", "P3", "P4"]
    lines = [
        "##fileformat=VCFv4.2",
        "##contig=<ID=chr1,length=248956422>",
        "##contig=<ID=chr22,length=50818468>",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples),
    ]
    for i, pos in enumerate(range(16_000_000, 16_000_040)):  # chr1 is declared but never scanned
        gts = ["0/1", "0/0", "1/1", "0/1"] if i % 2 else ["0/0", "0/1", "0/0", "1/1"]
        lines.append(f"chr22\t{pos}\t.\tA\tG\t.\tPASS\t.\tGT\t" + "\t".join(gts))
    vcf.write_text("\n".join(lines) + "\n")

    provider = build_bundle(str(vcf), RunConfig(genome=BUILDS["GRCh38"]))
    assert provider.meta["autosome_mb"] == pytest.approx(50.818468)


def test_cli_run_and_bundle(tiny, tmp_path, capsys):
    bundle = str(tmp_path / "bundle.json")
    assert main(["bundle", "build", "--panel", tiny["panel"], "--build", "sim", "--out", bundle]) == 0
    out = str(tmp_path / "report")
    code = main(["run", tiny["modes"]["balanced"]["vcf"], "--build", "sim", "--ped", tiny["ped"],
                 "--controls", tiny["controls"], "--bundle", bundle, "--out", out])
    assert code == 0
    printed = capsys.readouterr().out
    assert "FALSE calls/sample" in printed and "score" not in printed
    ran = json.load(open(os.path.join(out, "report.json")))["provenance"]
    assert ran["command"].startswith("vcq run ") and tiny["ped"] in ran["command"]
    assert {"callset", "pedigree"} <= {f["role"] for f in ran["inputs"]}
    assert os.path.exists(os.path.join(out, "vcq.html"))


@pytest.mark.skipif(__import__("shutil").which("node") is None, reason="node is not installed")
def test_every_report_tab_renders_with_spectrum_and_sharing(result, tmp_path):
    """Every tab renders, spectrum and sharing views included, from a run where both ran (tests/report_smoke.js)."""
    import subprocess

    assert {"spectrum", "sharing"} <= {e.estimator for e in result.estimates}
    result.write(str(tmp_path))
    root = os.path.dirname(os.path.dirname(__file__))
    template = os.path.join(os.path.dirname(vcq.__file__), "report", "template.html")
    done = subprocess.run(["node", os.path.join(root, "report_smoke.js"), template, str(tmp_path / "report.json")],
                          capture_output=True, text=True)
    assert done.returncode == 0, done.stderr


@pytest.mark.skipif(__import__("shutil").which("node") is None, reason="node is not installed")
def test_chromosome_heatmap_gives_every_numeric_sample_id_a_row(result, tmp_path):
    """IDs that are all digits stay names, and a large cohort gets a taller plot (checked in report_smoke.js)."""
    data = result.to_dict()
    chroms = data["chromosomes"]
    copies = 1 + 900 // len(chroms["samples"])
    for key in ("ratio", "ratio_pass"):
        if chroms.get(key):
            chroms[key] = [row * copies for row in chroms[key]]
    chroms["samples"] = [str(1000 + 37 * i) for i in range(copies * len(chroms["samples"]))]
    data["samples"][0]["sample"] = chroms["samples"][0]
    path = tmp_path / "report.json"
    path.write_text(json.dumps(data))
    _report_js("report_smoke.js", path, "chrom_controls")


@pytest.mark.skipif(__import__("shutil").which("node") is None, reason="node is not installed")
def test_a_window_with_no_calls_is_drawn_as_a_block(result, tmp_path):
    """Its bar has no height, so it is shaded; an assembly gap stays blank (checked in report_smoke.js)."""
    data = result.to_dict()
    for row in data["windows"][1:3]:
        row.update(sites=0, nonref_genotypes=0, ratio=0.0, flag="dropout")
        if "ratio_pass" in row:
            row.update(ratio_pass=0.0, flag_pass="dropout")
    path = tmp_path / "report.json"
    path.write_text(json.dumps(data))
    _report_js("report_smoke.js", path)


def test_singleton_check_is_in_the_json(result):
    check = result.to_dict()["meta"]["singletons"]
    assert not check["flagged"] and check["s1"] > check["s2"] > 0
    assert check["expected_s1_per_mb"] is not None  # the tiny run has a bundle


def test_missing_singletons_lead_the_summary(result):
    from dataclasses import replace

    flagged = {**result.meta["singletons"], "flagged": True, "reason": "Too few singletons: test."}
    lines = replace(result, meta={**result.meta, "singletons": flagged}).summary().splitlines()
    # near the top, above the estimates
    assert any("RED FLAG" in line and "Too few singletons" in line for line in lines[:6])
    assert not any("RED FLAG" in line for line in result.summary().splitlines())


@pytest.mark.skipif(__import__("shutil").which("node") is None, reason="node is not installed")
def test_report_summary_tab_reads_the_headline(result, tmp_path):
    """The Summary tab leads with false calls per sample and the recall line, from ``headline``."""
    result.write(str(tmp_path))
    path = tmp_path / "report.json"
    head = result.headline
    precision = _report_js("report_smoke.js", path, "summary_precision")
    assert "false calls per sample" in precision and head["precision"]["agreement"]["text"] in precision
    recall = _report_js("report_smoke.js", path, "summary_recall")
    assert head["recall"]["chosen"]["label"] in recall
    table = _report_js("report_smoke.js", path, "summary_table")
    assert all(row["label"] in table for row in head["precision"]["rows"])


def _at_most(head, data):
    head["precision"]["range"] = {"at_most": 3.2}
    return "summary_precision", "At most 3</span> false calls per sample"


def _one_informative(head, data):
    rows = head["precision"]["rows"]
    for row in rows[1:]:
        row["tags"] = ["uninformative"]
    rows[0]["tags"] = []
    head["precision"]["range"] = rows[0]["per_sample"]
    return "summary_precision", f"from {rows[0]['label']}"


def _no_recall(head, data):
    head["recall"] = {"chosen": None, "others": [], "text": headline.NO_RECALL}
    return "summary_recall", headline.NO_RECALL


def _spectrum_not_run(head, data):
    head["spectrum"] = {"status": "not run", "reason": "no expectations bundle was supplied"}
    return "summary_spectrum", "Not run (no expectations bundle was supplied)."


def _only_the_singleton_flag(head, data):
    data["meta"]["singletons"].update(flagged=True, reason=None)
    head["red_flags"] = [{"key": "no_singletons", "text": "Worded by the headline."}]
    return "summary_flags", "None besides the flag above."


def _an_outlier_flag(head, data):
    head["red_flags"] = [{"key": "outliers", "text": "1 sample is an outlier for their group: U005"}]
    return "summary_flags", "1 sample is an outlier for their group: U005"


def _controls_threshold_from_the_json(head, data):
    chosen = head["recall"]["chosen"]
    chosen.update(estimator="controls", n_scored=12, n_found=11, n_missed_nearby=0)
    head["recall"]["min_controls"] = 20
    return "summary_recall", head["recall"]["text"]


@pytest.mark.skipif(__import__("shutil").which("node") is None, reason="node is not installed")
@pytest.mark.parametrize(
    "edit",
    [_at_most, _one_informative, _no_recall, _spectrum_not_run, _only_the_singleton_flag, _an_outlier_flag,
     _controls_threshold_from_the_json],
)
def test_report_summary_tab_handles_each_headline_shape(result, tmp_path, edit):
    """Each shape the headline can take reads as words on the Summary tab."""
    result.write(str(tmp_path))
    path = tmp_path / "report.json"
    data = json.loads(path.read_text())
    head = data["headline"]
    element, says = edit(head, data)
    path.write_text(json.dumps(data))
    assert says in _report_js("report_smoke.js", path, element)


@pytest.mark.skipif(__import__("shutil").which("node") is None, reason="node is not installed")
def test_report_leads_with_missing_singletons(result, tmp_path):
    """A flagged callset gets a banner above the tabs, on every tab (decision 0018)."""
    import subprocess

    result.write(str(tmp_path))
    path = tmp_path / "report.json"
    data = json.loads(path.read_text())
    root = os.path.dirname(os.path.dirname(__file__))
    template = os.path.join(os.path.dirname(vcq.__file__), "report", "template.html")
    smoke = ["node", os.path.join(root, "report_smoke.js"), template, str(path)]
    env = {**os.environ, "SMOKE_SHOW": "redflags"}
    clean = subprocess.run(smoke, capture_output=True, text=True, env=env)
    assert clean.returncode == 0, clean.stderr
    assert "Red flag" not in clean.stdout
    data["meta"]["singletons"].update(flagged=True, reason="Too few singletons: test.")
    path.write_text(json.dumps(data))
    flagged = subprocess.run(smoke, capture_output=True, text=True, env=env)
    assert flagged.returncode == 0, flagged.stderr
    assert "Red flag" in flagged.stdout and "Too few singletons: test." in flagged.stdout


def test_summary_marks_estimates_fitted_without_singletons(result):
    """Estimates fitted to a callset lacking singletons are marked unreliable (decision 0019)."""
    from dataclasses import replace

    marker = "unreliable: no singletons"
    assert marker not in result.summary()
    flagged = [replace(e, details={**e.details, "singletons_flagged": True}) if e.estimator == "spectrum" else e
               for e in result.estimates]
    changed = replace(result, estimates=flagged)
    lines = replace(changed, headline=headline.build(changed.to_dict())).summary().splitlines()
    spectrum = [line for line in lines if line.strip().startswith("gnomAD frequency-spectrum fit")]
    assert spectrum and all(marker in line for line in spectrum)
    assert not any(marker in line for line in lines if line.strip().startswith("gnomAD discovery curve"))


@pytest.mark.skipif(__import__("shutil").which("node") is None, reason="node is not installed")
def test_every_plot_and_table_can_be_exported(result, tmp_path):
    """CSV and SVG buttons on every plot, a CSV export on every table (tests/report_export.js)."""
    import subprocess

    result.write(str(tmp_path))
    root = os.path.dirname(os.path.dirname(__file__))
    template = os.path.join(os.path.dirname(vcq.__file__), "report", "template.html")
    done = subprocess.run(["node", os.path.join(root, "report_export.js"), template, str(tmp_path / "report.json")],
                          capture_output=True, text=True)
    assert done.returncode == 0, done.stderr


def test_every_plot_and_table_is_documented(result, tmp_path):
    """Each plot and table explains how it is made and how to read it (tests/report_docs.js)."""
    import subprocess

    result.write(str(tmp_path))
    root = os.path.dirname(os.path.dirname(__file__))
    template = os.path.join(os.path.dirname(vcq.__file__), "report", "template.html")
    done = subprocess.run(["node", os.path.join(root, "report_docs.js"), template, str(tmp_path / "report.json")],
                          capture_output=True, text=True)
    assert done.returncode == 0, done.stderr


# chr1 200-400 kb is a segdup; chr2 500-600 kb a named locus (as tests/integration/test_cli_difficult.py).
DIFFICULT_BED = "chr1\t200000\t400000\tsegdup\nchr2\t500000\t600000\tlocus\tTESTLOC\tTest locus\n"


@pytest.fixture(scope="module")
def difficult_json(tiny, tiny_kwargs, tmp_path_factory):
    """report.json from a run with a user BED of difficult regions on the simulated build."""
    out = tmp_path_factory.mktemp("difficult_report")
    bed = out / "difficult.bed"
    bed.write_text(DIFFICULT_BED)
    # The tiny bundle predates the split, so the run goes without one.
    kwargs = {k: v for k, v in tiny_kwargs.items() if k != "bundle"}
    vcq.run(tiny["modes"]["balanced"]["vcf"], difficult=[str(bed)], **kwargs).write(str(out))
    return out / "report.json"


def _report_js(script, report, show=None):
    import subprocess

    root = os.path.dirname(os.path.dirname(__file__))
    template = os.path.join(os.path.dirname(vcq.__file__), "report", "template.html")
    env = {**os.environ, **({"SMOKE_SHOW": show} if show else {})}
    done = subprocess.run(
        ["node", os.path.join(root, script), template, str(report)], capture_output=True, text=True, env=env
    )
    assert done.returncode == 0, done.stderr
    return done.stdout


@pytest.mark.skipif(__import__("shutil").which("node") is None, reason="node is not installed")
def test_report_lists_difficult_regions(difficult_json):
    """The difficult table lists the rest of the analysed region and the user's regions, documented, exportable."""
    data = json.loads(difficult_json.read_text())
    assert data["difficult"]["status"] == "on" and data["difficult"]["reference"] == "main slice"
    shown = _report_js("report_smoke.js", difficult_json, "difficult_rows")
    assert "Rest of the analysed region" in shown and "Test locus" in shown and "segdup" in shown
    assert "vs rest of the analysed region" in shown and "vs gnomAD" not in shown and "main slice" not in shown
    # Docs are named, not linked: a link would break from the output folder.
    assert "see docs/difficult-regions.md#sim-locus-testloc" in shown and "href" not in shown
    _report_js("report_docs.js", difficult_json)
    _report_js("report_export.js", difficult_json)


@pytest.mark.skipif(__import__("shutil").which("node") is None, reason="node is not installed")
def test_report_difficult_against_gnomad(difficult_json, tmp_path):
    """With a gnomAD reference the table reads against gnomAD and the PASS switch applies."""
    data = json.loads(difficult_json.read_text())
    d = data["difficult"]
    d["reference"] = "gnomAD"
    for row in d["rows"]:
        row.update(reference="gnomAD", expected_per_person_per_mb=700.0, ratio_pass=0.9, filtered=0.05, absent=0.02)
    for cells in [*d["intervals"].values(), *d["bins"].values()]:
        for c in cells:
            c.update(expected_per_person=(c["calls_per_person"] or 0) * 0.9, filtered=0.1, absent=0.05)
    path = tmp_path / "report.json"
    path.write_text(json.dumps(data))
    shown = _report_js("report_smoke.js", path, "difficult_rows")
    assert "vs gnomAD" in shown and "vs rest of" not in shown and "Test locus" in shown
    # The PASS view is the default, but intervals, bins and samples count every call: they say so.
    assert "ratio vs gnomAD (all calls)" in _report_js("report_smoke.js", path, "difficult_intervals_note")
    assert "all calls" not in _report_js("report_smoke.js", difficult_json, "difficult_intervals_note")
    _report_js("report_docs.js", path)


@pytest.mark.skipif(__import__("shutil").which("node") is None, reason="node is not installed")
@pytest.mark.parametrize(
    "difficult, says",
    [(None, "predates"), ({"status": "off: disabled by user"}, "disabled by user")],
)
def test_report_says_why_there_is_no_difficult_table(difficult_json, tmp_path, difficult, says):
    data = json.loads(difficult_json.read_text())
    if difficult is None:
        del data["difficult"]  # a schema-15 report
    else:
        data["difficult"] = difficult
    path = tmp_path / "report.json"
    path.write_text(json.dumps(data))
    assert says in _report_js("report_smoke.js", path, "difficult_note")


@pytest.mark.skipif(__import__("shutil").which("node") is None, reason="node is not installed")
def test_report_names_contigs_the_bundle_did_not_see(difficult_json, tmp_path):
    data = json.loads(difficult_json.read_text())
    data["meta"]["bundle_unseen_contigs"] = ["chr9", "chr10"]
    path = tmp_path / "report.json"
    path.write_text(json.dumps(data))
    assert "chr9, chr10" in _report_js("report_smoke.js", path, "verdicts")
    assert "chr9" not in _report_js("report_smoke.js", difficult_json, "verdicts")


@pytest.mark.skipif(__import__("shutil").which("node") is None, reason="node is not installed")
def test_report_gives_the_rate_at_a_fixed_cohort_size(difficult_json, tmp_path):
    """Too small a cohort says why there is no rate at 500 people; a larger one shows it."""
    data = json.loads(difficult_json.read_text())
    [tx] = [e for e in data["estimates"] if e["estimator"] == "transmission" and e["quantity"] == "fp_per_mb"]
    assert tx["details"]["fixed_size"] is None and tx["details"]["by_fraction"]
    assert "needs at least 500" in _report_js("report_smoke.js", difficult_json, "trio_size_note")
    tx["details"]["fixed_size"] = {"unrelated": 500, "singletons_per_mb": 12.9, "error_fraction": 0.05,
                                   "fp_per_mb": 0.645, "low": 0.5, "high": 0.8}
    path = tmp_path / "report.json"
    path.write_text(json.dumps(data))
    assert "0.645" in _report_js("report_smoke.js", path, "trio_size_table")
    assert "needs at least 500" not in _report_js("report_smoke.js", path, "trio_size_note")
    _report_js("report_docs.js", path)
