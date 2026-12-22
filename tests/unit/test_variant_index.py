"""The version 10 variant index: exact lookups, occupancy, and the files it writes."""

from __future__ import annotations

import pickle

import numpy as np
import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

from vcq.config import SIMULATED
from vcq.expectations.gnomad import BundleAccumulator, GnomadProvider, build_provider
from vcq.expectations.variant_index import (
    ABSENT,
    BLOCK,
    FILTERED,
    MARGIN,
    PASS,
    IndexBuilder,
    VariantIndex,
    allele_code,
)
from vcq.scan.territory import Territory

ALLELES = ["A", "C", "G", "T", "AT", "TA", "ACGT", "N"]


def _index(variants):
    builder = IndexBuilder()
    for v in variants:
        builder.add(*v)
    return builder.finish()


def test_snv_codes_are_exact_and_indel_codes_stay_out_of_their_range():
    codes = {allele_code(r, a) for r in "ACGT" for a in "ACGT"}
    assert codes == set(range(16))
    assert allele_code("a", "g") == allele_code("A", "G")
    for ref, alt in (("A", "AT"), ("AT", "A"), ("N", "A"), ("ACGT", "A")):
        code = allele_code(ref, alt)
        assert 16 <= code & ((1 << 14) - 1) and code < 1 << 30


def test_indels_whose_first_words_match_are_told_apart_by_the_second():
    # Version 10 as first proposed kept only 14 bits, and called such pairs the same variant.
    low = (1 << 14) - 1
    seen, pair = {}, None
    for n in range(1, 200_000):
        alt = "A" + "".join("ACGT"[(n >> (2 * k)) & 3] for k in range(9))
        code = allele_code("A", alt)
        if code & low in seen and seen[code & low][1] != code:
            pair = (seen[code & low][0], alt)
            break
        seen[code & low] = (alt, code)
    assert pair is not None
    index = _index([("chr1", 100, "A", pair[0], PASS)])
    assert index.status("chr1", 100, "A", pair[0]) == PASS
    assert index.status("chr1", 100, "A", pair[1]) == ABSENT


variants = st.lists(
    st.tuples(
        st.sampled_from(["chr1", "1", "chr2", "X"]),
        st.integers(1, 3 * BLOCK),
        st.sampled_from(ALLELES),
        st.sampled_from(ALLELES),
        st.sampled_from([PASS, FILTERED, MARGIN]),
    ),
    max_size=60,
)


@settings(max_examples=60, deadline=None)
@given(variants, st.integers(0, 2**32 - 1))
def test_lookups_match_a_plain_set_in_memory_and_after_saving(tmp_path_factory, rows, seed):
    rng = np.random.default_rng(seed)
    expected = {}
    for chrom, pos, ref, alt, status in rows:
        key = (chrom.removeprefix("chr"), pos, allele_code(ref, alt))
        expected[key] = max(expected.get(key, 0), status)
    built = _index(rows)
    saved = tmp_path_factory.mktemp("index")
    built.save(str(saved))
    loaded = pickle.loads(pickle.dumps(VariantIndex.load(str(saved))))
    probes = [(c, p, r, a) for c, p, r, a, _ in rows]
    probes += [(c, p + int(rng.integers(-2, 3)), r, a) for c, p, r, a, _ in rows]
    probes += [("chr3", 5, "A", "G"), ("1", 2 * BLOCK, "A", "C")]
    for index in (built, loaded):
        for chrom, pos, ref, alt in probes:
            status = expected.get((chrom.removeprefix("chr"), pos, allele_code(ref, alt)), ABSENT)
            want = ABSENT if status == MARGIN else status
            assert index.status(chrom, pos, ref, alt) == want
        counts = np.bincount([s for s in expected.values()], minlength=4)
        assert index.counts() == {"pass": counts[PASS], "filtered": counts[FILTERED], "margin": counts[MARGIN]}


def test_within_matches_version_9_bins_across_block_edges():
    positions = [BLOCK - 3, BLOCK + 4, 2 * BLOCK + 150, 5]
    index = _index([("1", p, "A", "G", MARGIN if p == 5 else PASS) for p in positions])
    probe = np.array([1, 5, 15, 16, BLOCK - 200, BLOCK, BLOCK + 220, 2 * BLOCK - 40, 2 * BLOCK + 155, 3 * BLOCK])
    bins = np.array(sorted({(p - 1) // 10 for p in positions}))
    for d in (0, 10, 200):
        lo = (np.maximum(probe - d, 1) - 1) // 10
        hi = (probe + d - 1) // 10
        v9 = np.searchsorted(bins, lo, side="left") < np.searchsorted(bins, hi, side="right")
        assert index.within("chr1", probe, d).tolist() == v9.tolist()
    assert index.within("2", probe, 200).tolist() == [False] * len(probe)


def test_files_are_small_and_decoded_one_block_at_a_time(tmp_path):
    rng = np.random.default_rng(1)
    pos = np.sort(rng.choice(np.arange(1, 4 * BLOCK), 200_000, replace=False))
    rows = [("chr1", int(p), "ACGT"[i % 4], "ACGT"[(i + 1) % 4], PASS) for i, p in enumerate(pos)]
    _index(rows).save(str(tmp_path))
    size = (tmp_path / "1.sites").stat().st_size
    assert size < 1.5 * len(rows)  # bytes per variant, against 8 for hashed keys
    index = VariantIndex.load(str(tmp_path))
    assert index.status("chr1", int(pos[0]), rows[0][2], rows[0][3]) == PASS
    assert len(index._cache) == 1


def _sites(n, seed=3):
    rng = np.random.default_rng(seed)
    sites = []
    for i, pos in enumerate(np.sort(rng.choice(np.arange(1, 3_000_000), n, replace=False))):
        chrom = "chr1" if i % 3 else "chr2"
        site = {
            "nfe": (int(rng.integers(1, 200)), 2000, 0),
            "afr": (int(rng.integers(0, 50)), 1000, 0),
            "total": (300, 3000, 0),
            "variant": (chrom, int(pos), "A", "GC"[i % 2]),
        }
        if i % 11 == 0:
            site = {"variant": site["variant"], "filtered": True}
        sites.append(site)
    return sites


def test_a_build_merged_from_parts_equals_one_pass(tmp_path):
    territory = Territory.from_regions([("chr1", 1, 2_000_000), ("chr2", 1, 2_000_000)], SIMULATED)
    sites = sorted(_sites(3000), key=lambda s: (s["variant"][0], s["variant"][1]))
    whole = build_provider(sites, {"nfe": 1.0, "afr": 1.0}, territory, min_people=10, margin=200)
    parts = [sites[:700], sites[700:1900], sites[1900:]]
    accs = []
    for part in parts:
        acc = BundleAccumulator(["nfe", "afr"], territory, 10, None, 200)
        for site in part:
            acc.add(site)
        accs.append(pickle.loads(pickle.dumps(acc)))  # as from a worker process
    for acc in accs[1:]:
        accs[0].merge(acc)
    merged = accs[0].finish({"nfe": 1.0, "afr": 1.0})
    assert merged.meta == whole.meta
    # Equal up to the order of floating-point sums.
    spectrum = whole.carrier_spectrum(40)
    np.testing.assert_allclose(merged.carrier_spectrum(40), spectrum, rtol=1e-9, atol=1e-12 * spectrum.max())
    for key in whole.sums:
        np.testing.assert_allclose(merged.sums[key], whole.sums[key], rtol=1e-12)
    assert merged.index.counts() == whole.index.counts()
    merged.save(str(tmp_path / "m"))
    back = GnomadProvider.load(str(tmp_path / "m"))
    for s in sites[:200]:
        assert back.variant_lookup().status(*s["variant"]) == whole.variant_lookup().status(*s["variant"])


def test_parts_for_other_groups_do_not_merge():
    t = Territory.from_regions([("chr1", 1, 1000)], SIMULATED)
    with pytest.raises(ValueError, match="groups"):
        BundleAccumulator(["nfe"], t).merge(BundleAccumulator(["afr"], t))
