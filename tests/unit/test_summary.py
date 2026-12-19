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
    assert "female 100% (2,921)" in text
    assert "ancestry" in text and "SAS <1%" in text
    assert "transmission (no pedigree: add --ped)" in text
    assert "agreement    " not in text


def test_no_sensitivity_estimate_gives_the_no_recall_message():
    assert NO_RECALL in make([est("allele_fraction", FP, 0.12, 0.10, 0.14)]).summary()


def test_a_result_without_a_headline_keeps_the_plain_summary():
    result = replace(make([est("allele_fraction", FP, 0.12, 0.10, 0.14)]), headline=None)
    assert "false positives per sample per Mb" in result.summary()
