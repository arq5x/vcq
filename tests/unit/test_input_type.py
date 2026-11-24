"""Joint versus merged input: detection rules and what merged input counts."""

from __future__ import annotations

import numpy as np
import pytest

from vcq.config import SIMULATED, RunConfig
from vcq.scan.counters import Accumulator
from vcq.scan.input_type import (
    MERGED_FRACTION,
    Evidence,
    detect,
    evidence,
    header_hints,
    resolve,
)
from vcq.scan.reader import Site
from vcq.scan.sketch import Pedigree


def ev(homref=0, nodepth=0, missing=0, nonref=100, has_ad=True):
    return Evidence(homref=homref, homref_nodepth=nodepth, missing=missing, nonref=nonref, has_ad=has_ad)


# ----------------------------------------------------------------- detection
def test_joint_when_non_carriers_are_called_reference():
    assert detect(ev(homref=1000, missing=20), [])[0] == "joint"


def test_merged_when_non_carriers_are_missing():
    kind, reason = detect(ev(homref=10, missing=990), [])
    assert kind == "merged" and "0.99" in reason


def test_merged_when_reference_calls_carry_no_depth():
    """``bcftools merge --missing-to-ref`` output: 0/0 with AD missing."""
    assert detect(ev(homref=1000, nodepth=990), [])[0] == "merged"


def test_threshold_is_inclusive():
    n = 1000
    at = int(MERGED_FRACTION * n)
    assert detect(ev(homref=n - at, missing=at), [])[0] == "merged"
    assert detect(ev(homref=n - at + 1, missing=at - 1), [])[0] == "joint"


def test_merge_header_lowers_the_threshold():
    mixed = ev(homref=800, missing=200)
    assert detect(mixed, [])[0] == "joint"
    assert detect(mixed, ["bcftools merge"])[0] == "merged"
    assert detect(ev(homref=980, missing=20), ["bcftools merge"])[0] == "joint"


def test_missing_to_ref_header_alone_means_merged():
    """Without AD, a --missing-to-ref merge is invisible except in the header."""
    hidden = ev(homref=1000, has_ad=False)
    assert detect(hidden, [])[0] == "joint"
    assert detect(hidden, ["bcftools merge", "bcftools merge --missing-to-ref"])[0] == "merged"


def test_no_non_variant_genotypes_is_joint_with_undefined_fraction():
    e = ev(homref=0, missing=0)
    assert e.unknown_fraction is None
    assert detect(e, [])[0] == "joint"


def test_header_hints():
    lines = [
        "##fileformat=VCFv4.2",
        "##bcftools_mergeCommand=merge -0 -Oz -o out.vcf.gz a.vcf.gz b.vcf.gz; Date=today",
        '##GATKCommandLine=<ID=GenotypeGVCFs,CommandLine="GenotypeGVCFs -V gendb://x">',
    ]
    assert header_hints(lines) == ["bcftools merge", "bcftools merge --missing-to-ref", "GATK GenotypeGVCFs"]
    assert header_hints(["##bcftools_mergeCommand=merge --missing-to-ref a b"])[-1] == "bcftools merge --missing-to-ref"
    assert header_hints(["##bcftools_mergeCommand=merge -Oz a b"]) == ["bcftools merge"]
    assert header_hints(["##source=GLnexus"]) == ["GLnexus"]


def test_resolve_override_keeps_what_detection_said():
    d = resolve("joint", ev(missing=1000), [])
    assert d.input_type == "joint" and d.source == "override" and d.detected == "merged"
    d = resolve("auto", ev(missing=1000), [])
    assert d.input_type == "merged" and d.source == "auto"
    assert d.to_dict()["evidence"]["unknown_fraction"] == 1.0


def test_resolve_rejects_unknown_type():
    with pytest.raises(ValueError):
        resolve("gvcf", ev(), [])


# ------------------------------------------------------------- accumulation
# Samples: father 0, mother 1, child 2, and three unrelated founders.
PED = Pedigree(
    samples=tuple(f"s{i}" for i in range(6)),
    founders=np.array([True, True, False, True, True, True]),
    trios=np.array([[2, 0, 1]]),
    sex=np.zeros(6, dtype=np.int8),
)


def site(gt, depth=20, pos=100):
    gt = np.array(gt, dtype=np.int8)
    ad_ref = np.where(gt == 0, depth, depth // 2).astype(np.int32)
    ad_alt = np.where(gt == 0, 0, depth // 2).astype(np.int32)
    ad_ref[gt < 0] = ad_alt[gt < 0] = -1
    return Site("chr1", pos, "A", "G", True, True, gt, ad_ref, ad_alt)


def counts(sites, input_type, common_af=0.05):
    acc = Accumulator(PED, RunConfig(genome=SIMULATED, input_type=input_type, common_af=common_af))
    for s in sites:
        acc.add(s)
    return acc.counters


def test_evidence_counts_raw_genotypes():
    s = site([1, -1, -1, 0, 0, 0])
    s.ad_ref[3] = s.ad_alt[3] = -1  # a 0/0 with no AD, as --missing-to-ref writes
    for kind in ("joint", "merged"):
        e = evidence(counts([s], kind))
        assert (e.homref, e.homref_nodepth, e.missing, e.nonref) == (3, 1, 2, 1)


def test_merged_singleton_transmission_reads_unknown_both_ways():
    """Father het singleton, mother and child ./.: informative only as hom-ref."""
    s = site([1, -1, -1, -1, -1, -1])
    joint, merged = counts([s], "joint"), counts([s], "merged")
    assert joint.rare_inf.sum() == 0  # mother unknown: not informative
    assert merged.rare_inf.sum() == 1 and merged.rare_tx.sum() == 0  # read as hom-ref, not inherited
    assert merged.rare_inf_u.sum() == 0  # kept unknown: not informative
    assert joint.rare_inf_u.sum() == 0  # bounded counters stay empty for joint input


def test_merged_transmission_with_confident_reference_mother():
    s = site([1, 0, 1, -1, -1, -1])
    merged = counts([s], "merged")
    assert merged.rare_inf.sum() == merged.rare_inf_u.sum() == 1
    assert merged.rare_tx.sum() == merged.rare_tx_u.sum() == 1


def test_merged_frequency_class_reads_unknown_as_reference():
    """Two het carriers among five founders: af 2/6 when ./. is skipped, 2/10 when read as 0/0."""
    sites = [site([1, 0, 0, 1, -1, -1], pos=p) for p in range(1, 4)]
    joint = counts(sites, "joint", common_af=0.3)
    merged = counts(sites, "merged", common_af=0.3)
    assert joint.class_ti["common"] == 3 and joint.class_ti["rare"] == 0
    assert merged.class_ti["rare"] == 3 and merged.class_ti["common"] == 0
