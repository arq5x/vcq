"""Unit tests for the gnomAD expectation provider (fast, no simulation)."""


import numpy as np
import pytest
from legacy_bundles import save_legacy, variants_of
from scipy.stats import hypergeom

from vcq.config import SIMULATED
from vcq.expectations.gnomad import (
    FILTERED_SUFFIX,
    VARIANTS_SUFFIX,
    GnomadProvider,
    allocate,
    ancestry_mix,
    build_provider,
    frequency_bins,
)
from vcq.expectations.known import KeyLookup
from vcq.expectations.variant_index import FILTERED, PASS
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
    path = str(tmp_path / "bundle")
    exp.save(path)
    back = GnomadProvider.load(path)
    # Mean carrier frequencies are stored as float32 (docs/decisions/0031).
    assert np.allclose(back.carrier_spectrum(30), exp.carrier_spectrum(30), rtol=1e-6)
    np.testing.assert_array_equal(back.cells_per_mb, exp.cells_per_mb)
    assert back.max_n == exp.max_n and back.genotypes == exp.genotypes
    # Its bundle.json also opens it, and lists every other file with its checksum.
    assert GnomadProvider.load(path + "/bundle.json").meta["files"]["core.npz"]["bytes"] > 0


def test_a_bundle_is_saved_as_a_folder_not_a_json_file(tmp_path, one_group):
    _, exp = one_group
    with pytest.raises(ValueError, match="folder"):
        exp.save(str(tmp_path / "bundle.json"))


def test_a_truncated_download_is_an_error(tmp_path, one_group):
    _, exp = one_group
    exp.save(str(tmp_path / "b"))
    core = tmp_path / "b" / "core.npz"
    core.write_bytes(core.read_bytes()[:-10])
    with pytest.raises(ValueError, match="download it again"):
        GnomadProvider.load(str(tmp_path / "b"))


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
    assert sites == [{"nfe": (3, 2000, 1), "total": (5, 4000, 1), "variant": ("chr1", 10, "A", "G")}]


def _write_vcf(path, info_keys, rows):
    header = '##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n' + "".join(
        f'##INFO=<ID={k},Number={"A" if k.startswith(("AC", "nhomalt")) else 1},Type=Integer,Description="x">\n'
        for k in info_keys
    )
    path.write_text(header + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n" + "\n".join(rows) + "\n")
    return str(path)


def test_reader_reads_the_joint_release_total(tmp_path):
    """The v4 joint file spells its totals AC_joint/AN_joint/nhomalt_joint, with no plain AC."""
    from vcq.scan.reader import gnomad_sites, total_field

    assert total_field("{stat}_{group}", "AC") == "AC"
    assert total_field("{stat}_joint_{group}", "nhomalt") == "nhomalt_joint"
    assert total_field("{group}_{stat}", "AN") == "AN"
    keys = ("AC_joint", "AN_joint", "nhomalt_joint", "AC_joint_nfe", "AN_joint_nfe", "nhomalt_joint_nfe")
    row = "chr1\t10\t.\tA\tG\t.\tPASS\t" + ";".join(f"{k}={v}" for k, v in zip(keys, (5, 4000, 1, 3, 2000, 1)))
    path = _write_vcf(tmp_path / "joint.vcf", keys, [row])
    sites = list(gnomad_sites(path, ["nfe"], field_format="{stat}_joint_{group}"))
    assert sites == [{"nfe": (3, 2000, 1), "total": (5, 4000, 1), "variant": ("chr1", 10, "A", "G")}]


def test_reader_refuses_a_total_the_file_lacks(tmp_path):
    from vcq.scan.reader import gnomad_sites

    keys = ("AC_nfe", "AN_nfe", "nhomalt_nfe")
    path = _write_vcf(tmp_path / "g.vcf", keys, ["chr1\t10\t.\tA\tG\t.\tPASS\tAC_nfe=3;AN_nfe=2000;nhomalt_nfe=1"])
    with pytest.raises(ValueError, match="all-of-gnomAD total"):
        list(gnomad_sites(path, ["nfe"]))
    assert len(list(gnomad_sites(path, ["nfe"], with_total=False))) == 1


def test_reader_yields_a_record_spanning_two_regions_once(tmp_path):
    """An index query returns overlapping records; a deletion reaching into the next region is read once."""
    import pysam

    from vcq.scan.reader import gnomad_sites

    keys = ("AC", "AN", "nhomalt", "AC_nfe", "AN_nfe", "nhomalt_nfe")
    info = ";".join(f"{k}={v}" for k, v in zip(keys, (5, 4000, 1, 3, 2000, 1)))
    rows = [f"chr1\t98\t.\tACGTACGT\tA\t.\tPASS\t{info}", f"chr1\t150\t.\tC\tT\t.\tPASS\t{info}"]
    plain = _write_vcf(tmp_path / "g.vcf", keys, rows)
    path = plain + ".gz"
    pysam.tabix_compress(plain, path, force=True)
    pysam.tabix_index(path, preset="vcf", force=True)
    sites = list(gnomad_sites(path, ["nfe"], regions=["chr1:1-100", "chr1:101-200"]))
    assert [s["variant"][1] for s in sites] == [98, 150]


def test_bundle_keeps_its_variants_and_finds_them_after_loading(tmp_path):

    rng = np.random.default_rng(5)
    sites = panel_sites(rng, 3000, 500)
    for i, site in enumerate(sites):
        site["variant"] = ("chr1", 100 + 10 * i, "A", "G")
    exp = build_provider(sites, {"a": 1.0}, territory=_T2)
    assert exp.n_known() == 500 and exp.meta["n_variants"] == 500
    look = exp.variant_lookup()
    assert look.status("chr1", 100, "A", "G") == PASS and look.status("1", 100, "A", "G") == PASS
    assert look.status("chr1", 100, "A", "T") == 0 and look.status("chr1", 101, "A", "G") == 0
    path = str(tmp_path / "bundle")
    exp.save(path)
    back = GnomadProvider.load(path)
    assert back.variant_lookup().status("chr1", 100 + 10 * 499, "A", "G") == PASS and back.n_known() == 500
    assert back.with_weights({"a": 1.0}).index is back.index
    (tmp_path / "bundle" / "sites" / "1.sites").unlink()
    with pytest.raises(ValueError, match="missing"):
        GnomadProvider.load(path)


def test_version_4_to_9_key_files_still_load(tmp_path):
    rng = np.random.default_rng(5)
    sites = panel_sites(rng, 3000, 50)
    for i, site in enumerate(sites):
        site["variant"] = ("chr1", 100 + 10 * i, "A", "G")
    exp = build_provider(sites, {"a": 1.0}, territory=_T2)
    path = str(tmp_path / "bundle.json")
    save_legacy(exp, path, 9, *variants_of(sites))
    back = GnomadProvider.load(path)
    assert back.meta["variants_file"] == "bundle.json" + VARIANTS_SUFFIX
    assert isinstance(back.variant_lookup(), KeyLookup) and back.n_known() == 50
    assert back.variant_lookup().status("chr1", 100, "A", "G") == PASS
    with pytest.raises(ValueError, match="rebuild"):
        back.save(str(tmp_path / "again"))
    (tmp_path / ("bundle.json" + VARIANTS_SUFFIX)).unlink()
    with pytest.raises(ValueError, match="variant keys"):
        GnomadProvider.load(path)


def test_bundle_without_variants_has_no_known_set(one_group, tmp_path):
    _, exp = one_group
    assert exp.variant_lookup() is None and "n_variants" not in exp.meta
    path = str(tmp_path / "bundle")
    exp.save(path)
    assert GnomadProvider.load(path).variant_lookup() is None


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
    path = str(tmp_path / "b")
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


@pytest.mark.parametrize("miss", [0.0, 0.3])
def test_truncated_spectrum_equals_the_full_convolution(miss):
    """carrier_spectrum cuts each group's carrier count off far in the tail; nothing measurable is lost."""
    from scipy.signal import fftconvolve
    from scipy.stats import binom

    rng = np.random.default_rng(3)
    exp = build_provider(panel_sites(rng, 5000, 3000, groups=("a", "b")), {"a": 0.7, "b": 0.3}, territory=_T1)
    n = 150
    full = np.zeros(n + 1)
    for cell, q in zip(exp.cells_per_mb, exp.q):
        pmf = np.ones(1)
        for g, n_g in enumerate(allocate(n, exp.weights)):
            pmf = fftconvolve(pmf, binom.pmf(np.arange(n_g + 1), n_g, q[g] * (1 - miss)))
        full += cell * np.clip(pmf, 0, None)
    assert np.allclose(exp.carrier_spectrum(n, miss), full, rtol=1e-9, atol=1e-12 * full.max())


def test_filtered_variants_are_known_but_not_in_the_spectrum(tmp_path):
    """A variant gnomAD saw but filtered (e.g. AS_VQSR) is not novel; one nobody carries (AC0) is not seen."""
    from vcq.scan.reader import gnomad_sites

    keys = ("AC", "AN", "nhomalt", "AC_nfe", "AN_nfe", "nhomalt_nfe")
    info = ";".join(f"{k}={v}" for k, v in zip(keys, (5, 4000, 1, 3, 2000, 1)))
    rows = [f"chr1\t10\t.\tA\tG\t.\tPASS\t{info}", f"chr1\t20\t.\tA\tG\t.\tAS_VQSR\t{info}",
            "chr1\t30\t.\tA\tG\t.\tAC0\tAC=0;AN=4000;nhomalt=0;AC_nfe=0;AN_nfe=2000;nhomalt_nfe=0"]
    path = _write_vcf(tmp_path / "f.vcf", keys, rows)
    assert len(list(gnomad_sites(path, ["nfe"]))) == 1
    sites = list(gnomad_sites(path, ["nfe"], filtered=True))
    assert sites[1] == {"variant": ("chr1", 20, "A", "G"), "filtered": True} and len(sites) == 2
    exp = build_provider(sites, {"nfe": 1.0}, territory=_T1, min_people=10)
    assert exp.meta["n_sites"] == 1 and exp.meta["n_filtered"] == 1
    look = exp.variant_lookup()
    # Version 6 and later also record which known variants were filtered.
    assert look.status("chr1", 20, "A", "G") == FILTERED and look.status("chr1", 30, "A", "G") == 0
    assert look.status("chr1", 10, "A", "G") == PASS and look.has_filtered
    assert exp.meta["n_filtered_variants"] == 1
    path = str(tmp_path / "bundle")
    exp.save(path)
    back = GnomadProvider.load(path)
    assert back.variant_lookup().status("chr1", 20, "A", "G") == FILTERED
    assert back.index.counts()["filtered"] == 1 and back.meta["n_filtered_variants"] == 1
    # The same from version 6-9 key files.
    legacy = str(tmp_path / "bundle.json")
    save_legacy(exp, legacy, 9, *variants_of(sites))
    old = GnomadProvider.load(legacy)
    assert old.meta["filtered_file"] == "bundle.json" + FILTERED_SUFFIX
    assert old.variant_lookup().status("chr1", 20, "A", "G") == FILTERED and len(old.filtered) == 1
    assert old.with_weights({"nfe": 1.0}).filtered is old.filtered


def test_an_empty_filtered_set_survives_save_and_load(tmp_path):
    sites = [{"nfe": (3, 2000, 1), "variant": ("chr1", 10, "A", "G")}]
    exp = build_provider(sites, {"nfe": 1.0}, territory=_T1, min_people=10)
    assert exp.index.counts()["filtered"] == 0 and exp.meta["n_filtered_variants"] == 0
    path = str(tmp_path / "bundle")
    exp.save(path)
    back = GnomadProvider.load(path)
    assert back.index.counts()["filtered"] == 0 and back.variant_lookup().has_filtered


def test_bundles_before_version_6_have_no_filtered_set(tmp_path):
    sites = [{"nfe": (3, 2000, 1), "variant": ("chr1", 10, "A", "G")}]
    exp = build_provider(sites, {"nfe": 1.0}, territory=_T1, min_people=10)
    path = str(tmp_path / "bundle.json")
    save_legacy(exp, path, 5, *variants_of(sites))
    back = GnomadProvider.load(path)
    look = back.variant_lookup()
    assert back.filtered is None and not look.has_filtered and look.status("chr1", 10, "A", "G") == PASS


def test_non_par_x_variants_are_known_but_not_in_the_spectrum():
    """The scan keeps non-PAR X out of the carrier spectrum, so the bundle must too.

    gnomAD counts an XY person as one allele on non-PAR X, so ``AN / 2``
    undercounts people there and the carrier frequency can exceed one
    (which made ``carrier_spectrum`` fail on a real exome bundle). PAR X is
    diploid and stays in, as it does in the scan.
    """
    from vcq.config import GRCH38

    territory = Territory.from_regions([("chr1", 1, 1_000_000), ("chrX", 1, 5_000_000)], GRCH38)
    common = {"nfe": (3, 2000, 1), "total": (5, 4000, 1)}
    # Non-PAR X: 900 carriers among "500" people (AN counts XY once).
    x_site = {"nfe": (1000, 1000, 100), "total": (1000, 1000, 100), "variant": ("chrX", 3_000_000, "A", "G")}
    par_site = {**common, "variant": ("chrX", 100_000, "A", "G")}
    sites = [{**common, "variant": ("chr1", 10, "A", "G")}, x_site, par_site]
    exp = build_provider(sites, {"nfe": 1.0}, territory=territory, min_people=10)
    assert exp.meta["n_sites"] == 2 and exp.meta["n_hemizygous_x"] == 1
    assert exp.variant_lookup().status("chrX", 3_000_000, "A", "G") == PASS
    assert (exp.q <= 1).all() and np.isfinite(exp.carrier_spectrum(50)).all()


# ---------------------------------------------- per-contig expectations (decision 0022)


def _two_contig_sites():
    """chr1 (1 Mb) holds three times as many carriers per Mb as chr2 (2 Mb), in group a only."""
    sites = []
    for i in range(30):  # chr1: 30 sites, carrier frequency 0.1 in a, 0.2 in b
        sites.append({"a": (100, 2000, 0), "b": (200, 2000, 0), "variant": ("chr1", 10 + i, "A", "G")})
    for i in range(20):  # chr2: 20 sites, same frequencies, twice the territory
        sites.append({"a": (100, 2000, 0), "b": (200, 2000, 0), "variant": ("chr2", 10 + i, "A", "G")})
    territory = Territory.from_regions([("chr1", 1, 1_000_000), ("chr2", 1, 2_000_000)], SIMULATED)
    return sites, territory


def test_per_contig_density_is_carriers_per_contig_mb():
    sites, territory = _two_contig_sites()
    exp = build_provider(sites, {"a": 0.5, "b": 0.5}, territory=territory)
    assert exp.nonref_per_mb_by_contig("a") == pytest.approx({"1": 30 * 0.1 / 1.0, "2": 20 * 0.1 / 2.0})
    assert exp.nonref_per_mb_by_contig("b") == pytest.approx({"1": 30 * 0.2 / 1.0, "2": 20 * 0.2 / 2.0})
    # The mix follows the weights, also after re-weighting.
    assert exp.nonref_per_mb_by_contig()["1"] == pytest.approx(0.5 * 3.0 + 0.5 * 6.0)
    assert exp.with_weights({"a": 1.0}).nonref_per_mb_by_contig() == pytest.approx(exp.nonref_per_mb_by_contig("a"))
    with pytest.raises(ValueError, match="no group"):
        exp.nonref_per_mb_by_contig("eas")


def test_per_contig_densities_average_to_the_genome_wide_one():
    sites, territory = _two_contig_sites()
    exp = build_provider(sites, {"a": 1.0, "b": 0.0}, territory=territory)
    by = exp.nonref_per_mb_by_contig()
    assert (by["1"] * 1.0 + by["2"] * 2.0) / 3.0 == pytest.approx(exp.nonref_per_mb())


def test_per_contig_sums_survive_save_and_load(tmp_path):
    sites, territory = _two_contig_sites()
    exp = build_provider(sites, {"a": 1.0}, territory=territory)
    path = str(tmp_path / "bundle")
    exp.save(path)
    assert GnomadProvider.load(path).nonref_per_mb_by_contig() == pytest.approx(exp.nonref_per_mb_by_contig())


def test_bundles_without_variant_positions_or_older_versions_have_no_per_contig_sums(one_group):
    _, exp = one_group  # sites carry no "variant" key
    assert exp.nonref_per_mb_by_contig() is None


def _windowed_bundle():
    """nfe carrier frequency 0.1 at 10 sites in chr1's first 100 kb, 20 in its second, 5 on chr2 at 1.5 Mb."""
    territory = Territory.from_regions([("chr1", 1, 2_000_000), ("chr2", 1, 2_000_000)], SIMULATED)
    sites = [{"nfe": (100, 2000, 0), "variant": ("chr1", 10 + i, "A", "G")} for i in range(10)]
    sites += [{"nfe": (100, 2000, 0), "variant": ("chr1", 100_010 + i, "A", "G")} for i in range(20)]
    sites += [{"nfe": (100, 2000, 0), "variant": ("chr2", 1_500_010 + i, "A", "G")} for i in range(5)]
    return build_provider(sites, {"nfe": 1.0}, territory=territory, min_people=10)


def test_per_window_expectation_sums_carrier_frequency_in_each_window():
    exp = _windowed_bundle()
    assert exp.nonref_by_window(100_000) == pytest.approx({("1", 0): 1.0, ("1", 1): 2.0, ("2", 15): 0.5})
    # A 1-Mb window adds up its ten 100-kb bins; other sizes need a multiple of the bin.
    assert exp.nonref_by_window(1_000_000) == pytest.approx({("1", 0): 3.0, ("2", 1): 0.5})
    assert exp.nonref_by_window(150_000) is None


def test_per_window_sums_survive_save_and_load_and_older_bundles_have_none(tmp_path):
    exp = _windowed_bundle()
    path = str(tmp_path / "bundle")
    exp.save(path)
    assert GnomadProvider.load(path).nonref_by_window(1_000_000) == pytest.approx(exp.nonref_by_window(1_000_000))
    exp.sums.pop("by_window")
    assert exp.nonref_by_window(1_000_000) is None
