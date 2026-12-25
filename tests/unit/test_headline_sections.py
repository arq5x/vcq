"""The headline's other parts: recall, spectrum, cohort, not measured, red flags, build."""

from __future__ import annotations

from vcq.estimators.base import Dependence, Estimate, Quantity
from vcq.headline import MIN_CONTROLS, NO_RECALL, build, cohort, not_measured, recall, red_flags, spectrum

META = {"autosome_mb": 36.05, "calls_per_mb": 736.35, "singletons_per_mb": 5.90, "assay": "exome"}


def sens(name, value, low, high, n=100, details=None, missing_as=None):
    e = Estimate(name, Quantity.SENSITIVITY, value, low, high, n, Dependence.NONE, "", details or {}, missing_as)
    return e.to_dict()


def controls(n, value=0.96, **details):
    return sens(
        "controls",
        value,
        value - 0.03,
        min(1.0, value + 0.02),
        n=n,
        details={"n_missed_nearby": 0, "recall_setting_aside_nearby": None, **details},
    )


def test_controls_with_enough_scored_are_chosen():
    out = recall([controls(54), sens("sharing", 0.94, 0.92, 0.96)])
    assert out["chosen"]["estimator"] == "controls"
    assert out["chosen"]["label"] == "positive controls"
    assert {"n_missed_nearby", "recall_setting_aside_nearby"} <= set(out["chosen"])
    assert [r["estimator"] for r in out["others"]] == ["sharing"]
    assert "positive controls" in out["text"]
    assert out["min_controls"] == MIN_CONTROLS


def test_too_few_controls_give_way_to_sharing():
    out = recall([controls(8), sens("sharing", 0.94, 0.92, 0.96)])
    assert out["chosen"]["estimator"] == "sharing"
    assert [r["estimator"] for r in out["others"]] == ["controls"]


def test_few_controls_alone_are_the_last_resort():
    out = recall([controls(8, value=0.75)])
    assert out["chosen"]["estimator"] == "controls"
    assert out["chosen"]["n_scored"] == 8 and out["chosen"]["n_found"] == 6
    assert out["text"] == "6 of 8 positive controls found (75%): only 8 could be scored, too few to measure recall."


def test_rarefaction_is_the_last_resort_after_the_others():
    out = recall([sens("rarefaction", 0.97, 0.40, 1.0), sens("sharing", 0.98, 0.5, 1.0)])
    assert out["chosen"]["estimator"] == "sharing"
    assert [r["estimator"] for r in out["others"]] == ["rarefaction"]
    assert recall([sens("rarefaction", 0.9, 0.88, 0.92)])["chosen"]["estimator"] == "rarefaction"


def test_lower_bound_is_the_last_resort():
    out = recall([sens("spectrum", 0.97, 0.40, 1.0)])
    assert out["chosen"]["estimator"] == "spectrum"
    assert "lower bound only" in out["chosen"]["tags"]
    assert out["others"] == []


def test_informative_reading_beats_an_earlier_lower_bound():
    out = recall([sens("transmission", 0.97, 0.40, 1.0), sens("spectrum", 0.95, 0.93, 0.97)])
    assert out["chosen"]["estimator"] == "spectrum"


def test_merged_input_keeps_the_lower_reading():
    out = recall(
        [
            sens("sharing", 0.97, 0.95, 0.98, missing_as="ref"),
            sens("sharing", 0.91, 0.89, 0.93, missing_as="no-call"),
        ]
    )
    assert out["chosen"]["value"] == 0.91
    assert out["others"] == []


def test_nothing_ran_gives_the_no_recall_message():
    out = recall([])
    assert out["chosen"] is None and out["others"] == []
    assert (
        out["text"]
        == NO_RECALL
        == (
            "Recall not measurable for this cohort: add positive controls (--controls), "
            "a pedigree with trios (--ped), or a gnomAD bundle (--bundle)."
        )
    )


def spectrum_fp(scale, ratios, by_label=(), observed_per_mb=None):
    n = len(ratios)
    details = {
        "scale_ratio": scale,
        "ratio": ratios,
        "bins": ["1", "2", "3-5", "6-10", "11-20", "21-50"][:n],
        # 10 sites per Mb over META's 36.05 Mb: 360 sites per bin unless given.
        "observed_per_mb": list(observed_per_mb) if observed_per_mb is not None else [10.0] * n,
        "by_label": list(by_label),
    }
    e = Estimate("spectrum", Quantity.FP_PER_MB, 0.49, 0.2, 1.4, 100, Dependence.NONE, "", details)
    return e.to_dict()


def test_spectrum_line():
    out = spectrum(
        [
            spectrum_fp(
                1.07,
                [1.618, 0.92, None, 1.02, 0.98],
                [{"label": "afr", "status": "ok"}, {"label": "eas", "status": "not covered"}],
            )
        ],
        meta=META,
    )
    assert out["text"] == (
        "7% more sites than expected; singletons 1.62x their expected share (where false calls collect); "
        "bins of two or more carriers within 8% of their expected share"
    )
    assert out["scale_ratio"] == 1.07
    assert out["singleton_ratio"] == 1.618
    assert out["bin_ratio_range"] == [0.92, 1.02]
    assert out["not_covered"] == ["eas"]


def test_spectrum_range_skips_bins_with_few_sites():
    # 0.5 sites per Mb over 36.05 Mb is 18 sites: too few to judge, however far off.
    out = spectrum([spectrum_fp(1.0, [1.1, 0.95, 0.0], observed_per_mb=[10, 10, 0.5])], meta=META)
    assert out["bin_ratio_range"] == [0.95, 0.95]
    assert out["text"].endswith("bins of two or more carriers within 5% of their expected share")


def test_spectrum_with_no_bin_beyond_singletons():
    out = spectrum([spectrum_fp(1.0, [0.5])], meta=META)
    assert out["bin_ratio_range"] is None
    assert out["text"] == (
        "0% more sites than expected; singletons 0.50x their expected share (where false calls collect)"
    )


def test_spectrum_reads_the_fp_reading():
    sensitivity = sens("spectrum", 0.97, 0.95, 0.99)
    out = spectrum([sensitivity, spectrum_fp(1.07, [0.92, 1.02])])
    assert out["scale_ratio"] == 1.07


def test_spectrum_without_a_fit():
    out = spectrum([spectrum_fp(None, [None, None])])
    assert out == {"status": "not run", "reason": "no spectrum fit to report"}


def test_spectrum_fewer_sites():
    assert spectrum([spectrum_fp(0.9, [1.0])])["text"].startswith("10% fewer sites")


def test_spectrum_not_run():
    out = spectrum([], [{"estimator": "spectrum", "reason": "no bundle"}])
    assert out == {"status": "not run", "reason": "no bundle"}


def sample(name, sex="female", outlier=""):
    return {"sample": name, "sex": sex, "outlier": outlier}


def run_dict(**kw):
    base = {
        "estimates": [],
        "skipped": [],
        "samples": [sample(f"s{i}") for i in range(2921)],
        "meta": {**META, "singletons": {"flagged": False, "reason": ""}},
        "fit": {},
        "pedigree_check": {"status": "ok", "n_contradicted_pairs": 0, "pairs": [], "excess_het": []},
        "ancestry": {"status": "ok", "counts": {"EUR": 2000, "AFR": 921}},
        "novel": {"status": "off", "reason": "no bundle"},
    }
    return {**base, **kw}


def test_all_one_sex_cohort_is_not_a_flag():
    result = run_dict()
    out = cohort(result)
    assert out["n_samples"] == 2921
    assert out["sex"] == {"female": 2921, "male": 0, "unknown": 0}
    assert out["sex_fraction"] == {"female": 1.0, "male": 0.0, "unknown": 0.0}
    assert out["ancestry"] == {"EUR": 2000, "AFR": 921}
    assert abs(sum(out["ancestry_fraction"].values()) - 1) < 1e-9
    assert red_flags(result) == []


def test_ancestry_empty_when_not_inferred():
    out = cohort(run_dict(ancestry={"status": "skipped", "reason": "simulated build"}))
    assert out["ancestry"] == {} and out["ancestry_fraction"] == {}


def texts(flags):
    return [f["text"] for f in flags]


def test_red_flags():
    pairs = [
        {"contradicts": True, "reason": "duplicate samples"},
        {"contradicts": True, "reason": "first-degree relatives"},
        {"contradicts": False, "reason": ""},
    ]
    result = run_dict(
        samples=[sample("a", outlier="het"), sample("b"), sample("c", outlier="")],
        pedigree_check={"status": "ok", "n_contradicted_pairs": 2, "pairs": pairs, "excess_het": [{"sample": "b"}]},
        meta={**META, "singletons": {"flagged": True, "reason": "No singletons: they were filtered."}},
        estimates=[controls(54, n_missed_nearby=3)],
    )
    flags = red_flags(result)
    assert [f["key"] for f in flags] == [
        "duplicates",
        "related",
        "excess_het",
        "outliers",
        "no_singletons",
        "controls_nearby",
    ]
    by_key = {f["key"]: f["text"] for f in flags}
    assert by_key["duplicates"] == "1 duplicate sample pair"
    assert by_key["related"] == "1 unexpected related pair"
    assert "excess heterozygosity" in by_key["excess_het"]
    assert by_key["outliers"].startswith("1 sample is an outlier") and "a" in by_key["outliers"]
    assert by_key["no_singletons"] == "No singletons: they were filtered."
    assert by_key["controls_nearby"] == (
        "3 control misses have a call nearby: check the controls file or pass --reference"
    )


def test_one_control_miss_nearby_reads_in_the_singular():
    result = run_dict(estimates=[controls(54, n_missed_nearby=1)])
    assert texts(red_flags(result)) == ["1 control miss has a call nearby: check the controls file or pass --reference"]


def test_control_misses_with_haplotype_matching_do_not_suggest_a_reference():
    result = run_dict(estimates=[controls(54, n_missed_nearby=2, haplotype_matching=True)])
    assert texts(red_flags(result)) == ["2 control misses have a call nearby: check the controls file"]


def test_pedigree_contradiction_flag():
    pairs = [{"contradicts": True, "reason": "listed as parent and child; unrelated"}] * 2
    result = run_dict(
        pedigree_check={"status": "ok", "n_contradicted_pairs": 2, "pairs": pairs, "excess_het": []},
        meta={**META, "pedigree": "cohort.ped", "singletons": {"flagged": False, "reason": ""}},
    )
    assert red_flags(result) == [{"key": "related", "text": "2 related pairs contradict the pedigree"}]


def test_outlier_list_names_five_then_counts():
    result = run_dict(samples=[sample(f"s{i}", outlier="het") for i in range(8)])
    assert texts(red_flags(result)) == ["8 samples are outliers for their group: s0, s1, s2, s3, s4 and 3 more"]


def test_singletons_flag_without_a_reason():
    result = run_dict(meta={**META, "singletons": {"flagged": True}})
    assert [f["key"] for f in red_flags(result)] == ["no_singletons"]


def novel_block(blind=6.6, checked=True, unchecked=0.0):
    return {
        "status": "on",
        "recurrent_min_carriers": 30,
        "neighbourhood_checked": checked,
        "all": {},
        "recurrent": {
            "artifact-shaped": {"sites": 10, "calls_per_sample": 4.2},
            "other representation": {"sites": 3, "calls_per_sample": 1.0},
            "gnomAD blind spot": {"sites": 5, "calls_per_sample": blind},
            "unexplained": {"sites": 7, "calls_per_sample": 3.1},
        },
        "unchecked": {"all": {}, "recurrent": {"sites": 2, "calls_per_sample": unchecked}},
    }


def test_not_measured():
    result = run_dict(skipped=[{"estimator": "hemizygous", "reason": "no males"}], novel=novel_block())
    items = {i["key"]: i["text"] for i in not_measured(result)}
    assert items["recurrent_errors"] == "recurrent errors: the X-based check did not run (no males)"
    assert items["recurrent_absent"] == (
        "~7 gnomAD-absent calls per sample at sites in at least 30 samples are unexplained or "
        "artifact-shaped; ~7 more lie where gnomAD has no data (not comparable)"
    )
    assert not_measured(run_dict()) == []


def test_not_measured_counts_below_one_keep_two_significant_digits():
    (item,) = not_measured(run_dict(novel=novel_block(blind=0.043)))
    assert "; ~0.043 more lie where gnomAD has no data" in item["text"]
    (item,) = not_measured(run_dict(novel=novel_block(blind=0.0)))
    assert "; ~0 more lie where gnomAD has no data" in item["text"]
    (item,) = not_measured(run_dict(novel=novel_block(blind=0.4)))
    assert "; ~0.4 more lie where gnomAD has no data" in item["text"]


def test_not_measured_without_gnomad_neighbourhood():
    (item,) = not_measured(run_dict(novel=novel_block(blind=0.0, checked=False, unchecked=3.1)))
    assert item["text"] == (
        "~7 gnomAD-absent calls per sample at sites in at least 30 samples are unexplained or "
        "artifact-shaped; gnomAD's neighbourhood not checked (bundle before version 9: rebuild)"
    )


def test_not_measured_with_contigs_the_bundle_did_not_read():
    (item,) = not_measured(run_dict(novel=novel_block(unchecked=2.0)))
    assert item["text"] == (
        "~7 gnomAD-absent calls per sample at sites in at least 30 samples are unexplained or "
        "artifact-shaped (gnomAD's neighbourhood not checked for ~2 of them: contigs the bundle did not read); "
        "~7 more lie where gnomAD has no data (not comparable)"
    )


def test_build_with_every_estimator_skipped():
    skipped = [
        {"estimator": n, "reason": "not available"}
        for n in (
            "allele_fraction",
            "sharing",
            "titv",
            "spectrum",
            "rarefaction",
            "controls",
            "transmission",
            "hemizygous",
        )
    ]
    out = build(run_dict(skipped=skipped, pedigree_check=None, ancestry={}, novel=None))
    assert set(out) == {"precision", "recall", "spectrum", "not_measured", "cohort", "red_flags"}
    assert out["recall"]["text"] == NO_RECALL
    assert out["spectrum"]["status"] == "not run"


def test_sex_not_inferred_without_x_says_why():
    unknown = [{**sample(f"s{i}"), "sex": "unknown"} for i in range(10)]
    out = cohort(run_dict(samples=unknown, meta={**META, "x_mb": 0.0}))
    assert out["sex_note"] == "not inferred: no X chromosome in this run"
    out = cohort(run_dict(samples=unknown, meta={**META, "x_mb": 1.5}))
    assert out["sex_note"] == "not inferred for any sample"
    both = [{**sample(f"s{i}"), "sex": "male" if i % 2 else "female"} for i in range(40)]
    assert cohort(run_dict(samples=both))["sex_note"] is None
