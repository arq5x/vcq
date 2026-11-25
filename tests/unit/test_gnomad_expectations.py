"""Unit tests for the gnomAD expectation provider (fast, no simulation)."""

import numpy as np
import pytest
from scipy.stats import hypergeom

from vcq.config import SIMULATED
from vcq.expectations.gnomad import GnomadProvider, allocate, ancestry_mix, build_provider, frequency_bins
from vcq.scan.territory import Territory

_T1 = Territory.from_regions([("chr1", 1, 1_000_000)], SIMULATED)
_T2 = Territory.from_regions([("chr1", 1, 2_000_000)], SIMULATED)


def panel_sites(rng, people, n_sites, groups=("a",)):
    """Random-mating panel sites with a rare-skewed frequency distribution."""
    sites = []
    for _ in range(n_sites):
        site, total_ac, total_hom = {}, 0, 0
        for g in groups:
            p = min(0.9, 10 ** rng.uniform(-4, 0))
            geno = rng.multinomial(people, [(1 - p) ** 2, 2 * p * (1 - p), p * p])
            site[g] = (int(geno[1] + 2 * geno[2]), 2 * people, int(geno[2]))
            total_ac += site[g][0]
            total_hom += site[g][2]
        site["total"] = (total_ac, 2 * people * len(groups), total_hom)
        sites.append(site)
    return sites


@pytest.fixture(scope="module")
def one_group():
    sites = panel_sites(np.random.default_rng(1), 5000, 4000)
    return sites, build_provider(sites, {"a": 1.0}, territory=_T2)


def test_allocate_sums_and_is_proportional():
    assert allocate(10, np.array([0.5, 0.3, 0.2])).tolist() == [5, 3, 2]
    assert allocate(7, np.array([0.5, 0.5])).sum() == 7
    assert allocate(3, np.array([1.0])).tolist() == [3]


def test_frequency_bins_mark_absent_groups():
    assert frequency_bins(np.array([0.0, 1.0]))[0] == -1
    assert frequency_bins(np.array([1e-9, 0.5]))[0] == 0


def test_spectrum_is_consistent_with_discovery_curve(one_group):
    _, exp = one_group
    spectrum = exp.carrier_spectrum(50)
    assert spectrum.shape == (51,)
    assert spectrum[1:].sum() == pytest.approx(exp.sites_per_mb(np.array([50]))[0], rel=1e-9)
    assert spectrum.sum() == pytest.approx(exp.cells_per_mb.sum(), rel=1e-9)


def test_binomial_projection_matches_exact_hypergeometric(one_group):
    """Within the n / panel bound, binning plus the binomial limit costs under 2%."""
    sites, exp = one_group
    n, people = exp.max_n, 5000
    carriers = np.array([s["a"][0] - s["a"][2] for s in sites])
    k = np.arange(n + 1)[:, None]
    exact = hypergeom.pmf(k, people, carriers[None, :], n).sum(axis=1) / 2.0
    got = exp.carrier_spectrum(n)
    for a, b in ((1, 1), (2, 2), (3, 5), (6, 20), (21, n)):
        assert got[a : b + 1].sum() == pytest.approx(exact[a : b + 1].sum(), rel=0.02)


def test_missed_genotypes_thin_the_spectrum(one_group):
    _, exp = one_group
    n = np.array([20])
    assert exp.sites_per_mb(n, miss=0.2)[0] < exp.sites_per_mb(n)[0]
    assert exp.carrier_spectrum(20, miss=1.0)[1:].sum() == pytest.approx(0.0, abs=1e-9)


def test_genotype_expectations_follow_panel_counts(one_group):
    sites, exp = one_group
    het = sum((s["a"][0] - 2 * s["a"][2]) / 5000 for s in sites) / 2.0
    hom = sum(s["a"][2] / 5000 for s in sites) / 2.0
    assert exp.genotypes["het"] == pytest.approx(het)
    assert exp.genotypes["homalt"] == pytest.approx(hom)
    assert exp.nonref_per_mb() == pytest.approx(het + hom, rel=1e-6)
    assert exp.genotypes["wahlund"] == pytest.approx(0.0, abs=1e-9)


def test_wahlund_term_is_twice_the_frequency_variance():
    site = {"a": (200, 2000, 10), "b": (1000, 2000, 250)}  # p = 0.1 and 0.5
    exp = build_provider([site], {"a": 0.5, "b": 0.5}, territory=_T1)
    assert exp.genotypes["wahlund"] == pytest.approx(2 * 0.04)  # Var of (0.1, 0.5) is 0.04
    assert exp.genotypes["het_admixed"] == pytest.approx(2 * 0.3 * 0.7)


def test_two_group_spectrum_respects_fixed_composition():
    """A variant fixed in one group and absent from the other has exactly n/2 carriers."""
    site = {"a": (2000, 2000, 1000), "b": (0, 2000, 0)}
    exp = build_provider([site], {"a": 0.5, "b": 0.5}, territory=_T1)
    spectrum = exp.carrier_spectrum(10)
    assert spectrum[5] == pytest.approx(1.0)
    assert np.delete(spectrum, 5).sum() == pytest.approx(0.0, abs=1e-9)


def test_novelty_counts_panel_private_variants():
    sites = [
        {"a": (1, 2000, 0), "total": (1, 4000, 0)},  # private to one person in group a
        {"a": (1, 2000, 0), "total": (2, 4000, 0)},  # also seen in another group
        {"a": (0, 2000, 0), "total": (1, 4000, 0)},  # private to someone outside group a
    ]
    exp = build_provider(sites, {"a": 1.0}, territory=_T1)
    assert exp.novel_per_mb == pytest.approx(1 / 1000)
    without_total = build_provider([{"a": (1, 2000, 0)}], {"a": 1.0}, territory=_T1)
    assert without_total.novel_per_mb is None


def test_low_an_sites_are_skipped_and_counted():
    sites = [{"a": (1, 100, 0)}, {"a": (5, 2000, 0)}]
    exp = build_provider(sites, {"a": 1.0}, territory=_T1, min_people=100)
    assert exp.meta["n_skipped"] == 1 and exp.meta["n_sites"] == 1


def test_bad_weights_are_rejected():
    with pytest.raises(ValueError):
        build_provider([{"a": (1, 2000, 0)}], {"a": 0.0}, territory=_T1)


def test_save_load_round_trip(tmp_path, one_group):
    _, exp = one_group
    path = str(tmp_path / "bundle.json")
    exp.save(path)
    back = GnomadProvider.load(path)
    assert np.allclose(back.carrier_spectrum(30), exp.carrier_spectrum(30))
    assert back.max_n == exp.max_n and back.genotypes == exp.genotypes


def test_reader_parses_gnomad_style_info(tmp_path):
    from vcq.scan.reader import gnomad_sites

    header = '##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n##FILTER=<ID=AC0,Description="x">\n' + "".join(
        f'##INFO=<ID={k},Number={"A" if k.startswith(("AC", "nhomalt")) else 1},Type=Integer,Description="x">\n'
        for k in ("AC", "AN", "nhomalt", "AC_nfe", "AN_nfe", "nhomalt_nfe")
    )
    rows = [
        "chr1\t10\t.\tA\tG\t.\tPASS\tAC=5;AN=4000;nhomalt=1;AC_nfe=3;AN_nfe=2000;nhomalt_nfe=1",
        "chr1\t20\t.\tA\tG\t.\tAC0\tAC=5;AN=4000;nhomalt=1;AC_nfe=3;AN_nfe=2000;nhomalt_nfe=1",
        "chr1\t30\t.\tA\tG,T\t.\tPASS\tAC=5,1;AN=4000;nhomalt=1,0;AC_nfe=3,1;AN_nfe=2000;nhomalt_nfe=1,0",
        "chr1\t40\t.\tC\tT\t.\tPASS\tAC=2;AN=4000;nhomalt=0",
    ]
    path = tmp_path / "gnomad.vcf"
    path.write_text(header + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n" + "\n".join(rows) + "\n")
    sites = list(gnomad_sites(str(path), ["nfe"]))
    assert sites == [{"nfe": (3, 2000, 1), "total": (5, 4000, 1)}]


# ---------------------------------------------- ancestry-derived weights


@pytest.fixture(scope="module")
def two_groups():
    rng = np.random.default_rng(4)
    a = panel_sites(rng, 5000, 3000, groups=("afr",))
    b = panel_sites(rng, 5000, 3000, groups=("nfe",))
    sites = []
    for x, y in zip(a, b):
        tot = (x["total"][0] + y["total"][0], x["total"][1] + y["total"][1], x["total"][2] + y["total"][2])
        sites.append({"afr": x["afr"], "nfe": y["nfe"], "total": tot})
    return sites


@pytest.mark.parametrize("w", [{"afr": 1.0, "nfe": 0.0}, {"afr": 0.3, "nfe": 0.7}, {"afr": 0.0, "nfe": 1.0}])
def test_reweighting_equals_building_with_those_weights(two_groups, w):
    """A bundle keeps per-group sums, so weights set after the build give the same expectations."""
    built = build_provider(two_groups, w, territory=_T2)
    later = build_provider(two_groups, {"afr": 0.5, "nfe": 0.5}, territory=_T2).with_weights(w)
    for key, value in built.genotypes.items():
        assert later.genotypes[key] == pytest.approx(value, abs=1e-9), key
    assert later.novel_per_mb == pytest.approx(built.novel_per_mb)
    assert np.allclose(later.carrier_spectrum(20), built.carrier_spectrum(20))
    assert later.max_n == built.max_n
    assert later.meta["weights"] == pytest.approx(w)


def test_zero_weight_groups_stay_in_the_bundle(two_groups, tmp_path):
    exp = build_provider(two_groups, {"afr": 0.0, "nfe": 1.0}, territory=_T2)
    assert exp.groups == ("afr", "nfe")
    path = str(tmp_path / "b.json")
    exp.save(path)
    back = GnomadProvider.load(path).with_weights({"afr": 1.0})
    assert back.genotypes_by_group()["afr"]["het"] == pytest.approx(back.genotypes["het"])
    with pytest.raises(ValueError):
        back.with_weights({"sas": 1.0})


def test_ancestry_mix_maps_labels_and_counts_the_rest():
    labels = ["EUR"] * 6 + ["AFR"] * 2 + ["AMR"] * 3 + ["UNKNOWN", "SAS"]
    mix = ancestry_mix(labels, groups=("afr", "nfe", "eas"))
    assert mix["weights"] == pytest.approx({"afr": 0.25, "nfe": 0.75})
    assert mix["covered"] == {"AFR": 2, "EUR": 6}
    # SAS is mapped but this bundle lacks sas, so it is not covered either.
    assert mix["not_covered"] == {"AMR": 3, "SAS": 1, "UNKNOWN": 1}
    assert ancestry_mix(["AMR", "UNKNOWN"])["weights"] == {}
    assert ancestry_mix(["SAS"])["weights"] == {"sas": 1.0}
