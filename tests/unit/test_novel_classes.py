"""Classifying gnomAD-absent sites by likely cause."""

from __future__ import annotations

import numpy as np
import pytest

from vcq.config import SIMULATED
from vcq.novel import classify, inbreeding_f, summarize, target_edge_distance
from vcq.scan.territory import Territory


def test_low_allele_balance_is_artifact_shaped():
    site = ("chr1", 500, "A", "G", 40, 2881, 40, 0, 200, 1000)  # AB 0.2
    assert classify([(site, "main")], None, None)[0]["class"] == "artifact-shaped"


def test_hom_alt_excess_is_artifact_shaped():
    site = ("chr1", 500, "A", "G", 168, 2753, 83, 85, 2000, 4000)  # exp hom ~5.5, F >> 0.3
    assert classify([(site, "main")], None, None)[0]["class"] == "artifact-shaped"


def test_hardy_weinberg_site_with_no_gnomad_nearby_is_a_blind_spot():
    site = ("chr1", 8438266, "T", "TG", 2377, 544, 1379, 998, 34000, 68000)

    def nowhere(chrom, pos, d):
        return np.zeros(len(pos), bool)

    row = classify([(site, "main")], nowhere, None)[0]
    assert row["class"] == "gnomAD blind spot"
    assert row["gnomad_within_10bp"] is False and row["gnomad_within_200bp"] is False


def test_a_gnomad_record_nearby_is_other_representation():
    site = ("chr1", 500, "A", "G", 3, 97, 3, 0, 15, 30)

    def everywhere(chrom, pos, d):
        return np.ones(len(pos), bool)

    assert classify([(site, "main")], everywhere, None)[0]["class"] == "other representation"


def test_gnomad_only_at_a_distance_is_unexplained():
    site = ("chr1", 500, "A", "G", 3, 97, 3, 0, 15, 30)

    def far_only(chrom, pos, d):
        return np.full(len(pos), d > 10)

    assert classify([(site, "main")], far_only, None)[0]["class"] == "unexplained"


def test_split_complex_variant_is_other_representation():
    a = ("chr1", 32672759, "AT", "A", 289, 2632, 279, 10, 2700, 5900)
    b = ("chr1", 32672762, "T", "A", 289, 2632, 279, 10, 2700, 5900)
    rows = classify([(a, "main"), (b, "main")], None, None)
    assert [r["class"] for r in rows] == ["other representation"] * 2


def test_split_complex_variant_needs_the_same_contig():
    a = ("chr1", 32672759, "AT", "A", 289, 2632, 279, 10, 2700, 5900)
    b = ("chr2", 32672762, "T", "A", 289, 2632, 279, 10, 2700, 5900)
    assert {r["class"] for r in classify([(a, "main"), (b, "main")], None, None)} == {"unexplained"}


def test_co_carried_singletons_are_not_matched():
    a = ("chr1", 10, "A", "G", 1, 99, 1, 0, 5, 10)
    b = ("chr1", 15, "C", "T", 1, 99, 1, 0, 5, 10)
    assert {r["class"] for r in classify([(a, "main"), (b, "main")], None, None)} == {"unexplained"}


def test_no_occupancy_never_calls_blind_spot():
    site = ("chr1", 500, "A", "G", 300, 2500, 280, 20, 3000, 6000)
    row = classify([(site, "main")], lambda c, p, d: None, None)[0]
    assert row["class"] == "unexplained"
    assert row["gnomad_within_10bp"] is None and row["gnomad_within_200bp"] is None


def test_no_ad_skips_allele_balance():
    site = ("chr1", 500, "A", "G", 40, 2881, 40, 0, 0, 0)
    row = classify([(site, "main")], None, None)[0]
    assert row["het_ab"] is None
    assert row["class"] == "unexplained"


def test_few_carriers_are_not_judged_for_shape():
    site = ("chr1", 500, "A", "G", 9, 91, 9, 0, 10, 100)  # AB 0.1, but only 9 carriers
    assert classify([(site, "main")], None, None)[0]["class"] == "unexplained"


def test_rows_keep_order_slice_and_rounded_evidence():
    a = ("chr1", 500, "A", "G", 40, 2881, 40, 0, 200, 1000)
    b = ("chr1", 900, "C", "T", 2, 98, 2, 0, 7, 21)
    rows = classify([(a, "main"), (b, "difficult")], None, None)
    assert [(r["pos"], r["slice"]) for r in rows] == [(500, "main"), (900, "difficult")]
    assert list(rows[0]) == [
        "chrom",
        "pos",
        "ref",
        "alt",
        "carriers",
        "slice",
        "het",
        "hom_alt",
        "hom_ref",
        "het_ab",
        "inbreeding_f",
        "gnomad_within_10bp",
        "gnomad_within_200bp",
        "target_edge_distance",
        "class",
    ]
    assert rows[0]["het_ab"] == 0.2
    assert rows[1]["het_ab"] == pytest.approx(0.3333)
    assert rows[0]["target_edge_distance"] is None


def test_inbreeding_f_follows_hardy_weinberg():
    f, exp_hom = inbreeding_f(25, 50, 25)
    assert f == pytest.approx(0.0) and exp_hom == pytest.approx(25.0)
    f, exp_hom = inbreeding_f(50, 0, 50)
    assert f == pytest.approx(1.0)
    assert inbreeding_f(100, 0, 0) == (None, 0.0)
    assert inbreeding_f(0, 0, 0) == (None, 0.0)


def test_target_edge_distance_is_negative_in_the_padding(tmp_path):
    bed = tmp_path / "t.bed"
    bed.write_text("chr1\t99\t200\nchr1\t1000\t1100\n")  # 1-based 100-200 and 1001-1100
    targets = Territory.from_bed(str(bed), 0, SIMULATED)
    assert target_edge_distance("chr1", 100, targets) == 0
    assert target_edge_distance("chr1", 150, targets) == 50
    assert target_edge_distance("chr1", 195, targets) == 5
    assert target_edge_distance("chr1", 210, targets) == -10
    assert target_edge_distance("chr1", 95, targets) == -5
    assert target_edge_distance("chr1", 990, targets) == -11
    assert target_edge_distance("1", 1001, targets) == 0
    assert target_edge_distance("chr2", 150, targets) is None
    row = classify([(("chr1", 210, "A", "G", 1, 9, 1, 0, 5, 10), "main")], None, targets)[0]
    assert row["target_edge_distance"] == -10


def test_recurrent_threshold_is_one_percent_with_a_floor_of_five():
    assert summarize([], 2921, neighbourhood_checked=True)["recurrent_min_carriers"] == 30
    assert summarize([], 100, neighbourhood_checked=True)["recurrent_min_carriers"] == 5


def test_summary_counts_main_sites_and_calls_per_sample_by_class():
    sites = [
        (("chr1", 500, "A", "G", 40, 60, 40, 0, 200, 1000), "main"),  # artifact-shaped, recurrent
        (("chr1", 900, "C", "T", 2, 98, 2, 0, 10, 20), "main"),  # unexplained
        (("chr1", 950, "C", "T", 3, 97, 3, 0, 15, 30), "main"),  # unexplained
        (("chr1", 990, "C", "T", 80, 20, 80, 0, 100, 1000), "difficult"),  # left out
    ]
    s = summarize(classify(sites, None, None), 100, neighbourhood_checked=True)
    assert s["status"] == "on"
    assert set(s["all"]) == {"artifact-shaped", "other representation", "gnomAD blind spot", "unexplained"}
    assert s["all"]["artifact-shaped"] == {"sites": 1, "calls_per_sample": 0.4}
    assert s["all"]["unexplained"] == {"sites": 2, "calls_per_sample": 0.05}
    assert s["all"]["gnomAD blind spot"] == {"sites": 0, "calls_per_sample": 0.0}
    assert s["recurrent"]["artifact-shaped"] == {"sites": 1, "calls_per_sample": 0.4}
    assert s["recurrent"]["unexplained"] == {"sites": 0, "calls_per_sample": 0.0}


def test_a_contig_gnomad_did_not_read_is_never_a_blind_spot():
    from vcq.expectations.gnomad import OCCUPANCY_MARGIN, build_provider

    territory = Territory.from_regions([("chr1", 1000, 2000), ("chr2", 1000, 2000)], SIMULATED)
    panel = [{"nfe": (3, 2000, 0), "variant": ("chr1", 1500, "A", "G")}]
    provider = build_provider(panel, {"nfe": 1.0}, territory, min_people=10, margin=OCCUPANCY_MARGIN)
    unread = ("chr3", 1500, "A", "G", 3, 97, 3, 0, 15, 30)
    empty = ("chr2", 1500, "A", "G", 3, 97, 3, 0, 15, 30)
    rows = classify([(unread, "main"), (empty, "main")], provider.gnomad_within, None)
    assert rows[0]["gnomad_within_200bp"] is None and rows[0]["class"] == "unexplained"
    assert rows[1]["gnomad_within_200bp"] is False and rows[1]["class"] == "gnomAD blind spot"


def test_a_split_variant_across_slices_is_other_representation():
    a = ("chr1", 32672759, "AT", "A", 289, 2632, 279, 10, 2700, 5900)
    b = ("chr1", 32672765, "T", "A", 289, 2632, 279, 10, 2700, 5900)
    rows = classify([(a, "main"), (b, "difficult")], None, None)
    assert [(r["slice"], r["class"]) for r in rows] == [
        ("main", "other representation"),
        ("difficult", "other representation"),
    ]


def test_summary_counts_unexplained_sites_whose_neighbourhood_was_not_checked():
    from vcq.expectations.gnomad import OCCUPANCY_MARGIN, build_provider

    territory = Territory.from_regions([("chr1", 1000, 2000), ("chr2", 1000, 2000)], SIMULATED)
    panel = [{"nfe": (3, 2000, 0), "variant": ("chr1", 1500, "A", "G")}]
    provider = build_provider(panel, {"nfe": 1.0}, territory, min_people=10, margin=OCCUPANCY_MARGIN)
    sites = [
        (("chr3", 1500, "A", "G", 6, 94, 6, 0, 30, 60), "main"),  # unread contig: unexplained, unchecked
        (("chr2", 1500, "A", "G", 6, 94, 6, 0, 30, 60), "main"),  # read, empty: blind spot
    ]
    s = summarize(classify(sites, provider.gnomad_within, None), 100, neighbourhood_checked=True)
    assert s["neighbourhood_checked"] is True
    assert s["unchecked"]["all"] == {"sites": 1, "calls_per_sample": 0.06}
    assert s["unchecked"]["recurrent"] == {"sites": 1, "calls_per_sample": 0.06}
    assert s["recurrent"]["gnomAD blind spot"]["sites"] == 1


def test_summary_without_occupancy_says_the_neighbourhood_was_not_checked():
    sites = [(("chr1", 900, "C", "T", 6, 94, 6, 0, 30, 60), "main")]
    s = summarize(classify(sites, None, None), 100, neighbourhood_checked=False)
    assert s["neighbourhood_checked"] is False
    assert s["unchecked"]["recurrent"] == {"sites": 1, "calls_per_sample": 0.06}
