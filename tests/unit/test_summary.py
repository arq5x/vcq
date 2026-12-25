"""The terminal summary leads with the headline."""

from __future__ import annotations

from dataclasses import replace

from vcq import headline
from vcq.estimators.base import Dependence, Estimate, Quantity, Skipped
from vcq.headline import NO_RECALL
from vcq.results import RunResult

META = {"autosome_mb": 36.05, "x_mb": 1.5, "calls_per_mb": 736.35, "singletons_per_mb": 5.9, "assay": "exome"}


def est(name, quantity, value, low, high, n=100, details=None):
    return Estimate(name, quantity, value, low, high, n, Dependence.NONE, "", details or {}, None)


def make(estimates, skipped=(), **kw):
    samples = [{"sample": f"s{i}", "sex": "female"} for i in range(2921)]
    result = RunResult(
        label="x", estimates=estimates, skipped=list(skipped), samples=samples, chromosomes={}, windows=[],
        meta={**META, "n_off_target": 0},
        ancestry={"status": "ok", "n_sites": 1, "counts": {"EUR": 2500, "AFR": 400, "SAS": 5}}, **kw,
    )
    return replace(result, headline=headline.build(result.to_dict()))


FP = Quantity.FP_PER_MB
SENS = Quantity.SENSITIVITY


def test_summary_leads_with_the_answers():
    text = make(
        [
            est("allele_fraction", FP, 0.12, 0.10, 0.14),
            est("sharing", FP, 0.5, 0.2, 0.8),
            est("controls", SENS, 0.83, 0.71, 0.91, n=54, details={"n_missed_nearby": 7}),
        ],
        [Skipped("transmission", "no pedigree: add --ped")],
    ).summary()
    lines = text.splitlines()
    assert "2,921 samples" in lines[0]
    assert text.index("calls per sample") < text.index("FALSE calls/sample") < text.index("MISSED calls")
    assert "FALSE calls/sample" in text and "allele balance of rare hets" in text
    assert "45 of 54 positive controls found (83%, 71-91%); 7 misses have a call nearby" in text
    assert "all 2,921 are female and none male" in text  # one sex: a note, not shares
    assert "ancestry" in text and "SAS <1%" in text
    assert "transmission (no pedigree: add --ped)" in text
    assert "agreement    " not in text


def test_no_sensitivity_estimate_gives_the_no_recall_message():
    assert NO_RECALL in make([est("allele_fraction", FP, 0.12, 0.10, 0.14)]).summary()


def test_a_result_without_a_headline_keeps_the_plain_summary():
    result = replace(make([est("allele_fraction", FP, 0.12, 0.10, 0.14)]), headline=None)
    assert "false positives per sample per Mb" in result.summary()


def test_range_says_how_many_methods_it_spans():
    text = make([est("allele_fraction", FP, 0.12, 0.10, 0.14), est("titv", FP, 0.4, 0.34, 0.46)]).summary()
    assert "4 to 14 (range of 2 methods)" in text


def test_red_flags_have_their_own_line():
    samples = [{"sample": f"s{i}", "sex": "female", "outlier": "het" if i == 0 else ""} for i in range(20)]
    result = make([est("allele_fraction", FP, 0.12, 0.10, 0.14)])
    result = replace(result, samples=samples)
    text = replace(result, headline=headline.build(result.to_dict())).summary()
    (line,) = [x for x in text.splitlines() if x.strip().startswith("red flags")]
    assert line.split("red flags", 1)[1].strip() == "1 sample is an outlier for their group: s0"
    assert not any(x.strip().startswith("samples ") for x in text.splitlines())


def test_no_red_flags_says_so():
    text = make([est("allele_fraction", FP, 0.12, 0.10, 0.14)]).summary()
    assert "red flags             none: no duplicate, related or outlier samples flagged" in text


def test_fmt_count_keeps_small_counts_readable():
    from vcq.results import fmt_count

    assert [fmt_count(x) for x in (0.0, 1.4e-18, 0.00096, 0.043, 0.4, 0.95, 1.4, 66.6)] == [
        "0", "0", "<0.001", "0.043", "0.4", "0.95", "1", "67"]


def test_sex_line_says_when_sex_was_not_inferred():
    from vcq.results import _cohort_sex

    c = {"n_samples": 3, "sex": {"female": 0, "male": 0, "unknown": 3},
         "sex_fraction": {"female": 0.0, "male": 0.0, "unknown": 1.0},
         "sex_note": "not inferred: no X chromosome in this run"}
    assert _cohort_sex(c) == "not inferred: no X chromosome in this run"
    c = {**c, "sex": {"female": 3, "male": 0, "unknown": 0},
         "sex_fraction": {"female": 1.0, "male": 0.0, "unknown": 0.0}, "sex_note": None}
    assert _cohort_sex(c) == "female 100% (3), male 0% (0)"
