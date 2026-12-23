"""Property tests: invariants that must hold for arbitrary inputs.

The central one: counters are additive, so splitting a stream of sites at
any point and merging the two halves gives the counters of the whole. It
must hold for joint and for merged input, which fills extra counters.
"""

from __future__ import annotations

from dataclasses import replace
from unittest import mock

import numpy as np
from hypothesis import given, settings
from hypothesis import strategies as st

from vcq.config import SIMULATED, RunConfig
from vcq.expectations.known import KeyLookup, KnownVariants
from vcq.expectations.variant_index import FILTERED, PASS, IndexBuilder, VariantIndex
from vcq.scan.counters import CONTROL_FLANK, Accumulator, ControlSet, Counters
from vcq.scan.difficult import DifficultRegions, Region
from vcq.scan.reader import Site
from vcq.scan.sketch import Pedigree
from vcq.scan.tallies import RegionTallies
from vcq.scan.territory import Territory

N = 9  # samples: 6 founders, then one child of (0, 1) and two of (2, 3)
PED = Pedigree(
    samples=tuple(f"s{i}" for i in range(N)),
    founders=np.array([True] * 6 + [False] * 3),
    trios=np.array([[6, 0, 1], [7, 2, 3], [8, 2, 3]]),
    sex=np.array([1, 2, 1, 2, 1, 2, 1, 2, 1], dtype=np.int8),
)
#: The same cohort with founder 5 pruned from the carrier spectrum (decision 0012),
#: and the spectrum split by ancestry label (children's labels are ignored).
PRUNED = replace(PED, spectrum=np.array([True] * 5 + [False] * 4))
LABELS = np.array(["AFR", "AFR", "EUR", "EUR", "EUR", "AMR", "EUR", "EUR", "EUR"])
STRATIFIED = replace(
    PRUNED, strata={"AFR": LABELS == "AFR", "EUR": LABELS == "EUR", "AMR": LABELS == "AMR", "covered": LABELS != "AMR"}
)
#: The trio pairs and sibling pair as relatives, plus a duplicate pair among founders.
RELATED = replace(
    PED, relatives=((0, 6, "parent-child"), (2, 7, "parent-child"), (7, 8, "siblings"), (4, 5, "duplicate"))
)
CONFIG = RunConfig(genome=SIMULATED, window=1000, ab_bins=10)
MERGED = replace(CONFIG, input_type="merged")
#: gnomAD holds every variant at an even position, with either chr naming.
KNOWN = replace(CONFIG, known=KeyLookup(KnownVariants.from_variants(
    (chrom, pos, "A", alt) for chrom in ("1", "chr2", "X") for pos in range(2, 5001, 2) for alt in "CGT"
)))


def _filtered_index() -> VariantIndex:
    """The same variants, of which gnomAD filtered those at multiples of four (bundle version 10)."""
    builder = IndexBuilder()
    for chrom in ("1", "chr2", "X"):
        for pos in range(2, 5001, 2):
            for alt in "CGT":
                builder.add(chrom, pos, "A", alt, FILTERED if pos % 4 == 0 else PASS)
    return builder.finish()


KNOWN_FILTERED = replace(CONFIG, known=_filtered_index())
#: Controls on each contig, spread so some sites fall in two controls' windows.
CONTROLS = ControlSet.from_rows(
    [{"sample": f"s{i % N}", "chrom": chrom, "pos": pos, "ref": "A", "alt": "C"}
     for i, (chrom, pos) in enumerate((c, p) for c in ("chr1", "chr2", "chrX") for p in range(50, 5001, 150))],
    list(PED.samples),
)
TARGETED = replace(
    CONFIG,
    targets=Territory.from_regions([("chr1", 1, 2000), ("chrX", 3000, 4000)], SIMULATED, assay="exome"),
)

#: Two overlapping difficult regions (a category and a named locus) on chr1,
#: the category also on X, so some sites are in both, one, or neither.
DIFFICULT = DifficultRegions(
    SIMULATED,
    (
        Region(
            "segdup",
            "segdup",
            "segdup",
            Territory.from_regions([("chr1", 100, 2000), ("chr1", 3000, 3500), ("chrX", 1000, 3000)], SIMULATED),
        ),
        Region("locus:A", "locus", "A", Territory.from_regions([("chr1", 1500, 2500)], SIMULATED)),
    ),
    ("test",),
)
SPLIT_CONFIGS = tuple(replace(c, difficult=DIFFICULT) for c in (CONFIG, MERGED, KNOWN_FILTERED, TARGETED))


@st.composite
def sites(draw):
    chrom = draw(st.sampled_from(["chr1", "chr2", "chrX"]))
    gt = np.array(draw(st.lists(st.sampled_from([0, 0, 0, 1, 2, -1]), min_size=N, max_size=N)), dtype=np.int8)
    depth = np.array(draw(st.lists(st.integers(0, 40), min_size=N, max_size=N)), dtype=np.int32)
    alt = (depth * draw(st.floats(0, 1))).astype(np.int32)
    return Site(chrom, draw(st.integers(1, 5000)), "A", draw(st.sampled_from("CGT")), True,
                draw(st.booleans()), gt, depth - alt, alt, draw(st.booleans()))


def counters_of(stream, config=CONFIG, ped=PED, controls=CONTROLS) -> Counters:
    acc = Accumulator(ped, config, controls)
    for site in stream:
        acc.add(site)
    return acc.counters


def accumulate(stream, config, ped=PED, controls=CONTROLS) -> Accumulator:
    acc = Accumulator(ped, config, controls)
    for site in stream:
        acc.add(site)
    return acc


def assert_tallies_equal(a: RegionTallies, b: RegionTallies) -> None:
    for name in RegionTallies._ARRAYS:
        assert np.array_equal(getattr(a, name), getattr(b, name)), name
    for name in RegionTallies._DICTS:
        x, y = getattr(a, name), getattr(b, name)
        assert x.keys() == y.keys(), name
        assert all(np.array_equal(x[k], y[k]) for k in x), name


def assert_equal(a: Counters, b: Counters) -> None:
    for name in (Counters._PER_SAMPLE + Counters._PER_SAMPLE_AB + Counters._PER_TRIO
                 + Counters._PER_TRIO_CLASS + Counters._PER_SAMPLE_SPECTRUM + Counters._PER_PAIR):
        assert np.array_equal(getattr(a, name), getattr(b, name)), name
    for name in ("chrom_nonref", "chrom_novel", "chrom_gnomad_filtered", "chrom_het", "chrom_homalt",
                 "carrier_hist", "window_counts", "kb_sites"):
        x, y = getattr(a, name), getattr(b, name)
        assert x.keys() == y.keys(), name
        assert all(np.array_equal(x[k], y[k]) for k in x), name
    assert a.class_ti == b.class_ti and a.class_tv == b.class_tv
    assert a.class_sites == b.class_sites
    assert a.n_sites == b.n_sites and a.n_skipped == b.n_skipped
    assert a.n_off_target == b.n_off_target
    assert sorted(a.novel_sites) == sorted(b.novel_sites)
    assert a.control_obs == b.control_obs
    assert a.control_nearby.keys() == b.control_nearby.keys()
    assert all(sorted(a.control_nearby[k]) == sorted(b.control_nearby[k]) for k in a.control_nearby)
    assert a.n_spectrum == b.n_spectrum and a.strata == b.strata


@settings(max_examples=60, deadline=None)
@given(st.lists(sites(), min_size=0, max_size=40), st.integers(0, 40))
def test_merge_equals_single_pass(stream, cut):
    cut = min(cut, len(stream))
    merged = counters_of(stream[:cut]).merge(counters_of(stream[cut:]))
    assert_equal(merged, counters_of(stream))


@settings(max_examples=60, deadline=None)
@given(st.lists(sites(), min_size=0, max_size=40), st.integers(0, 40))
def test_merge_equals_single_pass_for_merged_input(stream, cut):
    cut = min(cut, len(stream))
    merged = counters_of(stream[:cut], MERGED).merge(counters_of(stream[cut:], MERGED))
    assert_equal(merged, counters_of(stream, MERGED))


@settings(max_examples=60, deadline=None)
@given(st.lists(sites(), min_size=0, max_size=40), st.integers(0, 40))
def test_merge_equals_single_pass_with_a_pruned_spectrum(stream, cut):
    cut = min(cut, len(stream))
    merged = counters_of(stream[:cut], ped=PRUNED).merge(counters_of(stream[cut:], ped=PRUNED))
    assert_equal(merged, counters_of(stream, ped=PRUNED))


@settings(max_examples=40, deadline=None)
@given(st.lists(sites(), min_size=1, max_size=30))
def test_carrier_hist_counts_the_spectrum_set_only(stream):
    full, pruned = counters_of(stream), counters_of(stream, ped=PRUNED)
    autosomal = [s for s in stream if s.chrom != "chrX"]
    assert pruned.n_spectrum == 5 and len(pruned.total_carrier_hist()) == 6
    assert pruned.total_carrier_hist().sum() == len(autosomal)
    carriers = sum(int((s.gt[:5] > 0).sum()) for s in autosomal)
    assert (np.arange(6) * pruned.total_carrier_hist()).sum() == carriers
    # Singletons are those of the unrelated set, in their carrier (decision 0033).
    assert pruned.single[5:].sum() == 0
    singles = [s for s in autosomal if int((s.gt[:5] > 0).sum()) == 1]
    assert pruned.single.sum() == len(singles)
    # Genotype counts do not depend on the set.
    for name in ("het", "homalt", "missing", "homref"):
        assert np.array_equal(getattr(full, name), getattr(pruned, name)), name


@settings(max_examples=60, deadline=None)
@given(st.lists(sites(), min_size=0, max_size=40))
def test_singleton_transmission_counts_only_the_carrier_parent(stream):
    # PED: trios (6; 0, 1), (7; 2, 3), (8; 2, 3); all parents are founders.
    c = counters_of(stream)
    expected_inf = np.zeros(3, dtype=np.int64)
    expected_inh = np.zeros(3, dtype=np.int64)
    for site in stream:
        if site.chrom == "chrX":
            continue
        g = site.gt
        if int((g[:6] > 0).sum()) != 1:
            continue
        carrier = int(np.argmax(g[:6] > 0))
        for t, (child, father, mother) in enumerate(PED.trios):
            inf = ((g[father] == 1 and g[mother] == 0) or (g[mother] == 1 and g[father] == 0)) and g[child] >= 0
            if inf:
                if carrier in (father, mother):
                    expected_inf[t] += 1
                else:
                    expected_inh[t] += 1
    assert c.rare_inf.tolist() == expected_inf.tolist()
    # With every parent a founder, a het parent at a singleton site is its carrier.
    assert c.inherited_inf.sum() == expected_inh.sum() == 0


@settings(max_examples=60, deadline=None)
@given(st.lists(sites(), min_size=0, max_size=40), st.integers(0, 40))
def test_merge_equals_single_pass_with_ancestry_strata(stream, cut):
    cut = min(cut, len(stream))
    merged = counters_of(stream[:cut], ped=STRATIFIED).merge(counters_of(stream[cut:], ped=STRATIFIED))
    assert_equal(merged, counters_of(stream, ped=STRATIFIED))


@settings(max_examples=40, deadline=None)
@given(st.lists(sites(), min_size=1, max_size=30))
def test_each_stratum_counts_its_own_spectrum_samples(stream):
    c = counters_of(stream, ped=STRATIFIED)
    autosomal = [s for s in stream if s.chrom != "chrX"]
    # The pruned founder (5, the only AMR) is in no stratum; children never are.
    assert c.strata == {"all": 5, "AFR": 2, "EUR": 3, "AMR": 0, "covered": 5}
    for name, members in (("all", [0, 1, 2, 3, 4]), ("AFR", [0, 1]), ("EUR", [2, 3, 4]), ("covered", [0, 1, 2, 3, 4])):
        hist = c.total_carrier_hist(name)
        assert len(hist) == len(members) + 1 and hist.sum() == len(autosomal), name
        assert (np.arange(len(hist)) * hist).sum() == sum(int((s.gt[members] > 0).sum()) for s in autosomal), name
    assert np.array_equal(c.total_carrier_hist(), counters_of(stream, ped=PRUNED).total_carrier_hist())


@settings(max_examples=60, deadline=None)
@given(st.lists(sites(), min_size=0, max_size=40), st.integers(0, 40))
def test_merge_equals_single_pass_with_relative_pairs(stream, cut):
    cut = min(cut, len(stream))
    for config in (CONFIG, MERGED):
        merged = counters_of(stream[:cut], config, RELATED).merge(counters_of(stream[cut:], config, RELATED))
        assert_equal(merged, counters_of(stream, config, RELATED))


@settings(max_examples=60, deadline=None)
@given(st.lists(sites(), min_size=0, max_size=40), st.integers(0, 40))
def test_counts_by_carriers_merge_and_start_with_the_singletons(stream, cut):
    cut = min(cut, len(stream))
    with mock.patch("vcq.scan.counters.FIXED_SIZE", 2):
        whole = counters_of(stream)
        assert whole.tx_carriers.shape[1] > 1
        assert np.array_equal(whole.tx_carriers[:, 0], whole.tx_by_class[:, :, :2])
        assert_equal(counters_of(stream[:cut]).merge(counters_of(stream[cut:])), whole)


@settings(max_examples=40, deadline=None)
@given(st.lists(sites(), min_size=1, max_size=30))
def test_sharing_counts_are_consistent(stream):
    c = counters_of(stream, ped=RELATED)
    assert c.private_inf.shape == (4, 2, 3)
    assert (c.private_shared <= c.private_inf).all() and (c.rare_shared <= c.rare_shared_inf).all()
    assert (c.rare_alt >= c.rare_shared_inf).all()  # at least one outside allele each
    assert (c.rare_alt_sq >= c.rare_alt).all()
    # A duplicate pair's private sites are carried by one of the two and no one else
    # (founders 4 and 5 have no other relatives).
    autosomal = [s for s in stream if s.chrom != "chrX"]
    only = sum(1 for s in autosomal if s.gt[4] > 0 and s.gt[5] >= 0 and ((s.gt > 0).sum() - (s.gt[5] > 0)) == 1)
    assert c.private_inf[3, 0].sum() == only
    assert counters_of(stream).n_pairs == 0


@settings(max_examples=40, deadline=None)
@given(st.lists(sites(), min_size=1, max_size=30))
def test_merge_is_order_independent(stream):
    half = len(stream) // 2
    ab = counters_of(stream[:half]).merge(counters_of(stream[half:]))
    ba = counters_of(stream[half:]).merge(counters_of(stream[:half]))
    assert_equal(ab, ba)


@settings(max_examples=40, deadline=None)
@given(st.lists(sites(), min_size=1, max_size=30))
def test_counts_are_consistent(stream):
    c = counters_of(stream)
    autosomal = [s for s in stream if s.chrom != "chrX"]
    assert c.het.sum() == sum(int((s.gt == 1).sum()) for s in autosomal)
    assert np.array_equal(sum(c.chrom_het.values(), np.zeros(N, dtype=np.int64)), c.het)
    assert np.array_equal(sum(c.chrom_homalt.values(), np.zeros(N, dtype=np.int64)), c.homalt)
    assert c.total_carrier_hist().sum() == len(autosomal)
    assert (c.rare_tx <= c.rare_inf).all() and (c.common_tx <= c.common_inf).all()
    assert c.single[~PED.founders].sum() == 0  # singletons are counted in founders only
    # Every autosomal genotype is exactly one of 0/0, het, hom-alt, ./.
    assert (c.homref + c.het + c.homalt + c.missing).sum() == N * len(autosomal)
    assert (c.homref_nodepth <= c.homref).all()
    assert c.rare_inf_u.sum() == c.common_inf_u.sum() == 0  # bounded counters are merged-only
    # The transmission classes split the main counts exactly.
    by_class = c.tx_by_class.sum(axis=1)
    for i, name in enumerate(("rare_inf", "rare_tx", "common_inf", "common_tx")):
        assert np.array_equal(by_class[:, i], getattr(c, name)), name
    # So do the transmission counts by het parent and spectrum class.
    by_parent = c.tx_parent.sum(axis=(1, 2))
    for i, name in enumerate(("rare_inf", "rare_tx", "common_inf", "common_tx")):
        assert np.array_equal(by_parent[:, i], getattr(c, name)), name
    assert c.tx_fraction.sum() <= c.tx_by_class.sum()
    by_parent = c.tx_parent_type.sum(axis=1)
    assert np.array_equal(by_parent, c.tx_by_class)
    # The spectra count every autosomal non-reference genotype, and every singleton.
    assert np.array_equal(c.spectrum_calls.sum(axis=1), c.het + c.homalt)
    assert np.array_equal(c.spectrum_single.sum(axis=1), c.single)
    shared = [s for s in autosomal if s.shares_position]
    if not shared:
        assert c.tx_by_class[:, 2].sum() == 0


@settings(max_examples=40, deadline=None)
@given(st.lists(sites(), min_size=1, max_size=30))
def test_merged_counts_are_consistent(stream):
    joint, merged = counters_of(stream), counters_of(stream, MERGED)
    # Reading unknown genotypes differently never changes what was written.
    for name in ("het", "homalt", "missing", "homref", "homref_nodepth", "x_het", "x_homalt"):
        assert np.array_equal(getattr(joint, name), getattr(merged, name)), name
    assert np.array_equal(joint.total_carrier_hist(), merged.total_carrier_hist())
    # Keeping unknown genotypes unknown can only remove informative trios.
    for inf, inf_u, tx, tx_u in (("rare_inf", "rare_inf_u", "rare_tx", "rare_tx_u"),
                                 ("common_inf", "common_inf_u", "common_tx", "common_tx_u")):
        assert (getattr(merged, inf_u) <= getattr(merged, inf)).all()
        assert (getattr(merged, tx_u) <= getattr(merged, tx)).all()
        assert (getattr(merged, tx_u) <= getattr(merged, inf_u)).all()


@settings(max_examples=60, deadline=None)
@given(st.lists(sites(), min_size=0, max_size=40), st.integers(0, 40))
def test_merge_equals_single_pass_with_targets(stream, cut):
    cut = min(cut, len(stream))
    merged = counters_of(stream[:cut], TARGETED).merge(counters_of(stream[cut:], TARGETED))
    assert_equal(merged, counters_of(stream, TARGETED))


@given(st.lists(sites(), min_size=0, max_size=40))
def test_off_target_sites_are_counted_not_scanned(stream):
    c = counters_of(stream, TARGETED)
    kept = [s for s in stream if s is not None and TARGETED.targets.contains(s.chrom, s.pos)]
    assert c.n_sites == len(kept) and c.n_off_target == sum(s is not None for s in stream) - len(kept)
    assert sum(int(a.sum()) for a in c.kb_sites.values()) == c.n_sites


def test_occupied_kb_counts_bins_with_a_site():
    def mk(pos):
        zeros = np.zeros(N, dtype=np.int32)
        return Site("chr1", pos, "A", "C", True, True, np.zeros(N, dtype=np.int8), zeros, zeros)

    c = counters_of([mk(10), mk(999), mk(1000), mk(1_000_500)])
    assert c.occupied_kb() == 3
    assert set(c.kb_sites) == {("chr1", 0), ("chr1", 1)}


@settings(max_examples=60, deadline=None)
@given(st.lists(sites(), min_size=0, max_size=40), st.integers(0, 40))
def test_merge_equals_single_pass_with_known_variants(stream, cut):
    cut = min(cut, len(stream))
    merged = counters_of(stream[:cut], KNOWN).merge(counters_of(stream[cut:], KNOWN))
    assert_equal(merged, counters_of(stream, KNOWN))


@settings(max_examples=60, deadline=None)
@given(st.lists(sites(), min_size=0, max_size=40), st.integers(0, 40))
def test_merge_equals_single_pass_with_filtered_variants(stream, cut):
    cut = min(cut, len(stream))
    merged = counters_of(stream[:cut], KNOWN_FILTERED).merge(counters_of(stream[cut:], KNOWN_FILTERED))
    assert_equal(merged, counters_of(stream, KNOWN_FILTERED))


@settings(max_examples=40, deadline=None)
@given(st.lists(sites(), min_size=1, max_size=30))
def test_calls_per_contig_split_by_gnomad_status(stream):
    """Every call is at a PASS, a filtered or an absent variant; X included."""
    c = counters_of(stream, KNOWN_FILTERED)
    for chrom in {s.chrom for s in stream}:
        here = [s for s in stream if s.chrom == chrom]

        def nonref(keep, here=here):
            return sum((((s.gt == 1) | (s.gt == 2)).astype(np.int64) for s in here if keep(s)),
                       np.zeros(N, dtype=np.int64))

        absent, filtered = nonref(lambda s: s.pos % 2 == 1), nonref(lambda s: s.pos % 4 == 0)
        assert np.array_equal(c.chrom_novel.get(chrom, np.zeros(N, dtype=np.int64)), absent)
        assert np.array_equal(c.chrom_gnomad_filtered.get(chrom, np.zeros(N, dtype=np.int64)), filtered)
        assert (absent + filtered <= c.chrom_nonref[chrom]).all()
    # Without the filtered set nothing is marked filtered; without either set, nothing at all.
    assert counters_of(stream, KNOWN).chrom_gnomad_filtered == {}
    assert counters_of(stream).chrom_novel == {} and counters_of(stream).chrom_gnomad_filtered == {}


@settings(max_examples=40, deadline=None)
@given(st.lists(sites(), min_size=1, max_size=30))
def test_novel_counts_are_consistent(stream):
    c = counters_of(stream, KNOWN)
    novel = [s for s in stream if s.pos % 2 == 1]
    autosomal = [s for s in novel if s.chrom != "chrX"]
    expected = sum(((s.gt == 1) | (s.gt == 2)).astype(np.int64) for s in autosomal) if autosomal else 0
    assert np.array_equal(c.novel, np.zeros(N, dtype=np.int64) + expected)
    carried = [s for s in novel if ((s.gt == 1) | (s.gt == 2)).any()]
    assert [t[:5] for t in c.novel_sites] == [
        (s.chrom, s.pos, s.ref, s.alt, int(((s.gt == 1) | (s.gt == 2)).sum())) for s in carried
    ]
    for t, s in zip(c.novel_sites, carried):
        assert len(t) == 10
        assert t[5:8] == (int((s.gt == 0).sum()), int((s.gt == 1).sum()), int((s.gt == 2).sum()))
    assert counters_of(stream).novel.sum() == 0 and counters_of(stream).novel_sites == []


@settings(max_examples=40, deadline=None)
@given(st.lists(sites(), min_size=1, max_size=30))
def test_windows_split_calls_by_gnomad_status_like_the_contigs(stream):
    """On autosomes, each contig's windows add up to its calls at filtered and absent variants."""
    c = counters_of(stream, KNOWN_FILTERED)
    for chrom in ("chr1", "chr2"):
        windows = [v for (name, _), v in c.window_counts.items() if name == chrom]
        filtered = sum(int(v[2]) for v in windows)
        absent = sum(int(v[3]) for v in windows)
        assert filtered == int(c.chrom_gnomad_filtered.get(chrom, np.zeros(N)).sum())
        assert absent == int(c.chrom_novel.get(chrom, np.zeros(N)).sum())
        assert all(v[2] + v[3] <= v[1] for v in windows)
    assert all(v[2] == v[3] == 0 for v in counters_of(stream).window_counts.values())


@settings(max_examples=40, deadline=None)
@given(st.lists(sites(), min_size=1, max_size=30))
def test_controls_collect_their_samples_nearby_calls(stream):
    c = counters_of(stream)
    for number, calls in c.control_nearby.items():
        row = CONTROLS.rows[number]
        for pos, ref, alt, g, _, _ in calls:
            assert abs(pos - row["pos"]) <= CONTROL_FLANK and g in (1, 2)
    expected = sum(
        1 for s in stream for row in CONTROLS.rows
        if s.chrom == row["chrom"] and abs(s.pos - row["pos"]) <= CONTROL_FLANK
        and s.gt[int(row["sample"][1:])] in (1, 2)
    )
    assert sum(len(v) for v in c.control_nearby.values()) == expected


@settings(max_examples=60, deadline=None)
@given(st.lists(sites(), min_size=0, max_size=40), st.integers(0, 40))
def test_merge_equals_single_pass_with_difficult_regions(stream, cut):
    cut = min(cut, len(stream))
    for config in SPLIT_CONFIGS:
        for ped in (PED, RELATED):
            whole = accumulate(stream, config, ped)
            a, b = accumulate(stream[:cut], config, ped), accumulate(stream[cut:], config, ped)
            assert_equal(a.counters.merge(b.counters), whole.counters)
            assert_equal(a.difficult.merge(b.difficult), whole.difficult)
            assert_tallies_equal(a.tallies.merge(b.tallies), whole.tallies)


@settings(max_examples=60, deadline=None)
@given(st.lists(sites(), min_size=0, max_size=40))
def test_main_plus_difficult_equals_unsplit(stream):
    for config in SPLIT_CONFIGS:
        unsplit = counters_of(stream, replace(config, difficult=None))
        split = accumulate(stream, config)
        main, hard = split.counters, split.difficult
        for name in ("het", "homalt", "x_het", "x_homalt", "missing", "homref", "ti", "tv", "novel"):
            assert np.array_equal(getattr(main, name) + getattr(hard, name), getattr(unsplit, name)), name
        for chrom, calls in unsplit.chrom_nonref.items():
            zero = np.zeros(N, dtype=np.int64)
            assert np.array_equal(main.chrom_nonref.get(chrom, zero) + hard.chrom_nonref.get(chrom, zero), calls)
        assert main.n_sites + hard.n_sites == unsplit.n_sites
        assert main.n_off_target == unsplit.n_off_target and hard.n_off_target == 0
        assert main.n_skipped == unsplit.n_skipped and hard.n_skipped == 0
        # Controls are observed on every site, into the main counters only.
        assert main.control_obs == unsplit.control_obs and hard.control_obs == {}
        assert sorted(main.control_nearby) == sorted(unsplit.control_nearby) and hard.control_nearby == {}


@settings(max_examples=60, deadline=None)
@given(st.lists(sites(), min_size=0, max_size=40))
def test_overlapping_regions_count_once_in_the_slice(stream):
    acc = accumulate(stream, SPLIT_CONFIGS[0])
    union = DIFFICULT.union()
    inside = [s for s in stream if union.contains(s.chrom, s.pos)]
    assert acc.difficult.n_sites == len(inside)
    assert acc.counters.n_sites == len(stream) - len(inside)
    nonref = [((s.gt == 1) | (s.gt == 2)).astype(np.int64) for s in inside]
    assert np.array_equal(
        sum(acc.difficult.chrom_nonref.values(), np.zeros(N, dtype=np.int64)), sum(nonref, np.zeros(N, dtype=np.int64))
    )
    # Each region's tallies count every site it holds, so a site in both counts in both;
    # hemizygous X (all of the simulated build's X) is left to the slice's counters.
    t = acc.tallies
    for r, region in enumerate(DIFFICULT.regions):
        held = [
            s
            for s in inside
            if region.intervals.contains(s.chrom, s.pos) and not SIMULATED.is_hemizygous_x(s.chrom, s.pos)
        ]
        calls = sum((((s.gt == 1) | (s.gt == 2)).astype(np.int64) for s in held), np.zeros(N, dtype=np.int64))
        assert np.array_equal(t.nonref[r], calls), region.key
        assert sum(int(v[0]) for (i, _), v in t.intervals.items() if i == r) == len(held)
        assert sum(int(v[0]) for (i, _, _), v in t.bins.items() if i == r) == len(held)
        assert sum(int(v[1]) for (i, _), v in t.intervals.items() if i == r) == int(calls.sum())
        assert int(t.ti_tv[r].sum()) == sum(int(((s.gt == 1) | (s.gt == 2)).sum()) for s in held if s.is_snv)


@settings(max_examples=60, deadline=None)
@given(st.lists(sites(), min_size=0, max_size=40))
def test_main_slice_ti_tv_and_het_ab_follow_the_region_rules(stream):
    """The main slice's Ti/Tv and het allele fractions are tallied as each region's are."""
    acc = accumulate(stream, SPLIT_CONFIGS[0])
    union = DIFFICULT.union()
    main = [s for s in stream if not union.contains(s.chrom, s.pos) and not SIMULATED.is_hemizygous_x(s.chrom, s.pos)]
    t = acc.tallies
    for k, transition in enumerate((True, False)):
        expected = sum(
            int(((s.gt == 1) | (s.gt == 2)).sum()) for s in main if s.is_snv and s.is_transition == transition
        )
        assert int(t.main_ti_tv[k]) == expected
    with_depth = sum(int(((s.gt == 1) & (s.ad_ref + s.ad_alt > 0)).sum()) for s in main)
    assert int(t.main_het_ab.sum()) == with_depth
    assert t.main_het_ab.shape == (SPLIT_CONFIGS[0].ab_bins,)
