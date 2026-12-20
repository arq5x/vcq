"""The headline's precision line: labels, status tags, framings, agreement sentence."""

from __future__ import annotations

import pytest

from vcq.agreement import assess
from vcq.estimators.base import Dependence, Estimate, Quantity
from vcq.headline import precision, tags

META = {"autosome_mb": 36.05, "calls_per_mb": 736.35, "singletons_per_mb": 5.90, "assay": "genome"}


def estimate(name, value, low, high, quantity=Quantity.FP_PER_MB, details=None, missing_as=None):
    return Estimate(name, quantity, value, low, high, 100, Dependence.NONE, "", details or {}, missing_as)


def fp(name, value, low, high, **kw):
    return estimate(name, value, low, high, **kw).to_dict()


def sens(name, value, low, high, **kw):
    return estimate(name, value, low, high, quantity=Quantity.SENSITIVITY, **kw).to_dict()


REAL = [  # FP per Mb, from the 2,921-sample exome run
    fp("allele_fraction", 0.119, 0.102, 0.138),
    fp("sharing", 0.115, 0.026, 0.184),
    fp("titv", 0.402, 0.342, 0.462),
    fp("spectrum", 0.490, 0.225, 1.388),
    fp("rarefaction", 0.698, 0.0, 2.483),
]


def influence(name, value, outlier=False, loo_value=None, loo_i2=None):
    return {
        "estimator": name,
        "value": value,
        "weight": 0.2,
        "residual": 0.0,
        "loo_value": loo_value,
        "loo_i2": loo_i2,
        "loo_residual": 0.0,
        "outlier": outlier,
    }


def fit(flagged, rows, quantity="fp_per_mb"):
    het = {
        "k": len(rows),
        "q": 1.0,
        "df": len(rows) - 1,
        "p": 0.5,
        "i2": 0.9 if flagged else 0.0,
        "tau2": 0.0,
        "tau": 0.0,
        "flagged": flagged,
        "influence": rows,
    }
    return {"heterogeneity": {quantity: het}, "agreement": {}}


FIT = fit(False, [influence(e["estimator"], e["value"]) for e in REAL])


def sentence(f):
    return precision(REAL, META, f)["agreement"]["text"]


def test_estimates_carry_their_plain_label():
    assert fp("titv", 0.4, 0.3, 0.5)["label"] == "Ti/Tv of singletons"
    assert REAL[0]["label"] == "allele balance of rare hets"


def test_per_sample_framings():
    row = precision(REAL, META, FIT)["rows"][0]
    assert row["estimator"] == "allele_fraction"
    assert row["label"] == "allele balance of rare hets"
    assert row["per_sample"] == pytest.approx(4.29, abs=0.01)
    assert row["per_sample_low"] == pytest.approx(0.102 * 36.05)
    assert row["per_sample_high"] == pytest.approx(0.138 * 36.05)
    assert row["per_1000_calls"] == pytest.approx(0.162, abs=0.001)
    assert row["private_share"] == pytest.approx(0.0202, abs=0.0005)
    assert row["tags"] == []


def test_private_share_needs_singletons():
    for meta in ({**META, "singletons_per_mb": 0.0}, {k: v for k, v in META.items() if k != "singletons_per_mb"}):
        assert precision(REAL, meta, FIT)["rows"][0]["private_share"] is None


def test_range_leaves_out_uninformative():
    p = precision(REAL, META, FIT)
    assert [r["tags"] for r in p["rows"] if r["estimator"] == "rarefaction"][0] == ["uninformative", "panel-dependent"]
    assert [r["tags"] for r in p["rows"] if r["estimator"] == "spectrum"][0] == ["panel-dependent"]
    assert p["range"] == pytest.approx([4.15, 17.66], abs=0.01)


def test_one_informative_estimate_gives_its_value():
    p = precision([fp("sharing", 0.1, 0.05, 0.2), fp("titv", 0.02, 0.0, 0.08)], META, {})
    assert p["range"] == pytest.approx(0.1 * 36.05)


def test_all_uninformative_gives_an_upper_bound():
    p = precision([fp("sharing", 0.01, 0.0, 0.05), fp("titv", 0.02, 0.0, 0.08)], META, {})
    assert p["range"] == {"at_most": pytest.approx(0.05 * 36.05)}


def test_no_rows_gives_no_range():
    p = precision([sens("controls", 0.98, 0.95, 0.99)], META, {})
    assert p["rows"] == [] and p["range"] is None and p["hemizygous"] is None
    assert p["agreement"] == {"text": None}


def test_not_flagged_sentence():
    # One of the five real readings has an interval reaching zero.
    assert sentence(FIT) == (
        "The 5 estimates agree within their intervals, but 1 of them is uninformative (its interval reaches zero)."
    )


def test_one_outlier_sentence():
    rows = [influence(e["estimator"], e["value"], loo_i2=0.7) for e in REAL]
    rows[2] = influence("titv", 0.402, outlier=True, loo_value=0.12, loo_i2=0.0)
    f = fit(True, rows)
    assert sentence(f) == (
        "The estimates disagree by more than their intervals allow. Without Ti/Tv of singletons "
        "the other 4 agree at 0.12 per Mb, about 4 false calls per sample, but 1 of them is uninformative "
        "(its interval reaches zero)."
    )
    titv = [r for r in precision(REAL, META, f)["rows"] if r["estimator"] == "titv"][0]
    assert titv["tags"] == ["outlier"]


def test_one_outlier_whose_removal_leaves_disagreement():
    rows = [influence(e["estimator"], e["value"]) for e in REAL]
    rows[2] = influence("titv", 0.402, outlier=True, loo_value=0.12, loo_i2=0.6)
    assert sentence(fit(True, rows)) == (
        "The estimates disagree by more than their intervals allow; Ti/Tv of singletons stand apart."
    )


def test_several_outliers_sentence():
    rows = [influence(e["estimator"], e["value"], loo_i2=0.0, loo_value=0.1) for e in REAL]
    for i in (0, 2, 3):
        rows[i]["outlier"] = True
    assert sentence(fit(True, rows)) == (
        "The estimates disagree by more than their intervals allow; allele balance of rare hets, "
        "Ti/Tv of singletons and gnomAD frequency-spectrum fit stand apart."
    )


def test_flagged_without_outliers_sentence():
    rows = [influence(e["estimator"], e["value"]) for e in REAL]
    assert sentence(fit(True, rows)) == (
        "The estimates disagree by more than their intervals allow; no single estimate accounts for it."
    )


def test_fewer_than_two_estimates_has_no_sentence():
    one = [REAL[0]]
    f = fit(False, [influence("allele_fraction", 0.119)])
    assert precision(one, META, f)["agreement"]["text"] is None
    assert precision(one, META, {"heterogeneity": {"fp_per_mb": None}})["agreement"]["text"] is None


def test_sentence_from_the_real_fit():
    objects = [estimate(e["estimator"], e["value"], e["low"], e["high"]) for e in REAL]
    text = precision(REAL, META, assess(objects))["agreement"]["text"]
    assert text.startswith("The ")


def test_titv_uncalibrated_on_exome_is_tagged():
    common = fp("titv", 0.4, 0.3, 0.5, details={"reference": "common"})
    gnomad = fp("titv", 0.4, 0.3, 0.5, details={"reference": "gnomad"})
    exome = {**META, "assay": "exome"}
    assert tags(common, exome, {}) == ["biased high on exomes"]
    assert tags(gnomad, exome, {}) == []
    assert tags(common, META, {}) == []


def test_sensitivity_lower_bound_only():
    assert tags(sens("spectrum", 0.95, 0.8, 0.9995), META, {}) == ["lower bound only", "panel-dependent"]
    assert tags(sens("transmission", 0.95, 0.92, 0.9995), META, {}) == []
    assert tags(sens("transmission", 0.95, 0.0, 0.99), META, {}) == []


def test_no_singletons_tag_and_order():
    e = fp("spectrum", 0.4, 0.0, 0.9, details={"singletons_flagged": True})
    assert tags(e, META, {}) == ["uninformative", "panel-dependent", "unreliable: no singletons"]


def test_hemizygous_is_its_own_line_and_out_of_the_range():
    p = precision([*REAL, fp("hemizygous", 1.234, 0.9, 1.6)], META, FIT)
    assert "hemizygous" not in [r["estimator"] for r in p["rows"]]
    assert p["range"] == pytest.approx([4.15, 17.66], abs=0.01)
    assert p["hemizygous"] == {
        "value": 1.234,
        "low": 0.9,
        "high": 1.6,
        "text": "recurrent errors, from X in males: 1.23 false calls per male per Mb of X",
    }


def test_merged_readings_are_tagged():
    """The fit as api._fit builds it holds only the ref reading; the unknown reading takes no fit tag."""
    from vcq.api import _fit

    objects = [estimate(e["estimator"], e["value"], e["low"], e["high"]) for e in REAL if e["estimator"] != "sharing"]
    readings = [
        estimate("sharing", 5.0, 4.8, 5.2, missing_as="ref"),
        estimate("sharing", 0.115, 0.026, 0.184, missing_as="unknown"),
    ]
    f = _fit([*objects, *readings])
    sharing_rows = [i for i in f["autosomal"]["heterogeneity"]["fp_per_mb"]["influence"] if i["estimator"] == "sharing"]
    assert len(sharing_rows) == 1 and sharing_rows[0]["outlier"]
    rows = precision([e.to_dict() for e in [*objects, *readings]], META, f)["rows"]
    tagged = {(r["estimator"], r["value"]): r["tags"] for r in rows}
    assert tagged[("sharing", 5.0)] == ["outlier", "unknown as ref"]
    assert tagged[("sharing", 0.115)] == ["unknown as unknown"]


def test_private_share_is_at_most_one():
    row = precision([fp("allele_fraction", 12.0, 11.0, 13.0)], META, {})["rows"][0]
    assert row["private_share"] == 1.0


HEMI = estimate("hemizygous", 1.234, 0.9, 1.6)


def run_fit(objects):
    """The run's fit as api.py builds it: all estimates, plus the autosomal ones."""
    f = assess(objects)
    f["autosomal"] = assess([e for e in objects if e.estimator != "hemizygous"])
    return f


def test_hemizygous_stays_out_of_the_agreement_sentence():
    objects = [estimate(e["estimator"], e["value"], e["low"], e["high"]) for e in REAL]
    f = run_fit([*objects, HEMI])
    assert f["heterogeneity"]["fp_per_mb"]["k"] == 6
    assert f["autosomal"]["heterogeneity"]["fp_per_mb"]["k"] == 5
    p = precision([*REAL, HEMI.to_dict()], META, f)
    assert p["agreement"]["text"] == precision(REAL, META, assess(objects))["agreement"]["text"]
    assert "hemizygous" not in p["agreement"]["text"] and "6" not in p["agreement"]["text"]
    assert [r["tags"] for r in p["rows"]] == [r["tags"] for r in precision(REAL, META, assess(objects))["rows"]]


def test_hemizygous_outlier_is_not_named():
    # Hemizygous far from five agreeing estimates: the whole fit flags it, the autosomal fit does not.
    agreeing = [
        estimate(n, 0.12, 0.10, 0.14) for n in ("allele_fraction", "sharing", "titv", "spectrum", "transmission")
    ]
    far = estimate("hemizygous", 5.0, 4.8, 5.2)
    f = run_fit([*agreeing, far])
    assert f["heterogeneity"]["fp_per_mb"]["flagged"]
    p = precision([e.to_dict() for e in [*agreeing, far]], META, f)
    assert p["agreement"]["text"] == "The 5 estimates agree within their intervals."


def test_fit_without_autosomal_part_falls_back():
    rows = [influence(e["estimator"], e["value"], loo_i2=0.7) for e in REAL]
    rows[2] = influence("titv", 0.402, outlier=True, loo_value=0.12, loo_i2=0.0)
    old = fit(True, rows)
    assert "autosomal" not in old
    assert sentence(old).startswith("The estimates disagree by more than their intervals allow. Without Ti/Tv")
    assert [r["tags"] for r in precision(REAL, META, old)["rows"] if r["estimator"] == "titv"][0] == ["outlier"]


def test_agreement_names_how_many_readings_are_uninformative():
    # chr22 of an exome: three of four intervals reach zero, so "agree" says little.
    ests = [fp("allele_fraction", 0.05, 0.02, 0.08), fp("rarefaction", 0.0, 0.0, 0.01),
            fp("spectrum", 0.01, 0.0, 1.1), fp("titv", 0.02, 0.0, 0.1)]
    rows = [influence(e["estimator"], e["value"], loo_i2=0.0) for e in ests]
    rows[0] = influence("allele_fraction", 0.05, outlier=True, loo_value=0.001, loo_i2=0.0)
    text = precision(ests, META, fit(True, rows))["agreement"]["text"]
    assert text == (
        "The estimates disagree by more than their intervals allow. Without allele balance of rare hets "
        "the other 3 agree at 0.001 per Mb, about 0.036 false calls per sample, but all 3 "
        "are uninformative (their intervals reach zero)."
    )
    rows = [influence(e["estimator"], e["value"]) for e in ests]
    text = precision(ests, META, fit(False, rows))["agreement"]["text"]
    assert text == (
        "The 4 estimates agree within their intervals, but 3 of them are uninformative (their intervals reach zero)."
    )


def test_agreement_at_zero_prints_zero_not_scientific_notation():
    ests = [fp("allele_fraction", 0.05, 0.02, 0.08), fp("rarefaction", 0.0, 0.0, 0.01),
            fp("spectrum", 0.01, 0.0, 1.1), fp("titv", 0.02, 0.0, 0.1)]
    rows = [influence(e["estimator"], e["value"], loo_i2=0.0) for e in ests]
    rows[0] = influence("allele_fraction", 0.05, outlier=True, loo_value=1.4e-18, loo_i2=0.0)
    text = precision(ests, META, fit(True, rows))["agreement"]["text"]
    assert "agree at 0 per Mb, about 0 false calls per sample" in text and "e-" not in text
