"""`vcq bundle gnomad` / `api.gnomad_bundle`: per-chromosome files, territory, fingerprint."""

import json

import numpy as np
import pysam
import pytest

from vcq.api import gnomad_bundle
from vcq.cli import main
from vcq.config import BUILDS, UsageError
from vcq.expectations.base import check_bundle, load_provider
from vcq.expectations.gnomad import GnomadProvider
from vcq.scan.territory import Territory

KEYS = ("AC", "AN", "nhomalt", "AC_nfe", "AN_nfe", "nhomalt_nfe")
JOINT_KEYS = tuple(k.replace("AC", "AC_joint").replace("AN", "AN_joint").replace("nhomalt", "nhomalt_joint")
                   for k in KEYS)


def _sites(tmp_path, name, rows, keys=KEYS, contigs=("chr1", "chr2", "chr3")):
    """A bgzipped, tabix-indexed sites VCF; every row has the same counts."""
    header = "##fileformat=VCFv4.2\n" + "".join(f"##contig=<ID={c},length=1000000>\n" for c in contigs) + "".join(
        f'##INFO=<ID={k},Number={"1" if k.startswith("AN") else "A"},Type=Integer,Description="x">\n' for k in keys
    )
    info = ";".join(f"{k}={v}" for k, v in zip(keys, (5, 4000, 1) + (3, 2000, 1) * (len(keys) // 3)))
    body = "".join(f"{c}\t{p}\t.\t{r}\t{a}\t.\tPASS\t{info}\n" for c, p, r, a in rows)
    plain = tmp_path / f"{name}.vcf"
    plain.write_text(header + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n" + body)
    path = str(plain) + ".gz"
    pysam.tabix_compress(str(plain), path, force=True)
    pysam.tabix_index(path, preset="vcf", force=True)
    return path


@pytest.fixture
def bed(tmp_path):
    path = tmp_path / "targets.bed"
    # Clear of GRCh38's shipped difficult regions, which the bundle sets aside.
    path.write_text("chr1\t220000\t221000\nchr2\t120000\t120100\nchr3\t200100\t200200\n")
    return str(path)


def test_per_chromosome_files_cover_their_contigs(tmp_path, bed):
    chr1 = _sites(tmp_path, "c1", [("chr1", 220500, "A", "G"), ("chr1", 240000, "C", "T")])
    chr2 = _sites(tmp_path, "c2", [("chr2", 120050, "G", "A")])
    exp = gnomad_bundle([chr1, chr2], assay="exome", targets=bed, padding=50, groups=("nfe",))

    assert exp.meta["contigs"] == ["chr1", "chr2"]
    assert exp.meta["missing_contigs"] == ["3"]
    # Denominator: padded targets on chr1 and chr2 only (BED is 0-based).
    assert exp.meta["callable_mb"] == pytest.approx((1100 + 200) / 1e6)
    # Fingerprint: the whole BED's, so a --chroms chr1,chr2 run accepts it.
    full = Territory.from_bed(bed, 50, BUILDS["GRCh38"])
    assert exp.meta["territory_fingerprint"] == full.fingerprint()
    # Only variants inside the padded targets are recorded.
    assert exp.meta["n_sites"] == 2
    assert exp.variant_lookup().status("1", 220500, "A", "G") == 1
    assert exp.variant_lookup().status("chr1", 240000, "C", "T") == 0


def test_the_build_reads_occupancy_past_the_padded_targets(tmp_path, bed):
    # Padded target chr1:219951-221050; 221150 is 100 bp past it, 221300 is 250 bp past.
    rows = [("chr1", 220500, "A", "G"), ("chr1", 221150, "C", "T"), ("chr1", 221300, "C", "T")]
    exp = gnomad_bundle([_sites(tmp_path, "c1", rows)], assay="exome", targets=bed, padding=50, groups=("nfe",))
    assert exp.meta["n_sites"] == 1 and exp.meta["n_margin_sites"] == 1
    assert exp.variant_lookup().status("chr1", 221150, "C", "T") == 0
    assert exp.index.counts() == {"pass": 1, "filtered": 0, "margin": 1}
    near = exp.gnomad_within("chr1", np.array([220500, 221150, 221300]), 0)
    assert near.tolist() == [True, True, False]
    assert exp.gnomad_within("chr1", [221040], 200).tolist() == [True]


def test_widened_spans_clip_at_one_and_merge():
    from vcq.api import _widened

    spans = [("chr1", 100, 200), ("chr1", 500, 600), ("chr1", 1001, 1100), ("chr1", 1800, 1900),
             ("chr2", 5000, 5000)]
    # 500-600 overlaps the first once widened, 1001-1100 touches it, 1800-1900 stays apart.
    assert _widened(spans, 200) == [("chr1", 1, 1300), ("chr1", 1600, 2100), ("chr2", 4800, 5200)]
    assert _widened(spans, 0) == spans


def test_bundles_before_version_9_warn_once_with_the_rebuild_command():
    from vcq.api import _old_gnomad_bundle

    message = _old_gnomad_bundle({"bundle_kind": "gnomad", "bundle_version": 8})
    assert message == (
        "gnomAD bundle version 8 has no transition densities or occupancy bins: titv is uncalibrated and "
        "absent sites are not compared with gnomAD's neighbourhood; rebuild with 'vcq bundle gnomad' for both"
    )
    assert _old_gnomad_bundle({"bundle_kind": "gnomad", "bundle_version": 9}) is None
    assert _old_gnomad_bundle({"bundle_version": 3}) is None  # empirical bundles never had them


def test_a_contig_in_two_files_is_refused(tmp_path, bed):
    a = _sites(tmp_path, "a", [("chr1", 220500, "A", "G")])
    b = _sites(tmp_path, "b", [("chr1", 220600, "A", "G")])
    with pytest.raises(UsageError, match="both"):
        gnomad_bundle([a, b], assay="exome", targets=bed, groups=("nfe",))


def test_files_with_no_territory_contig_are_refused(tmp_path, bed):
    other = _sites(tmp_path, "o", [("chr5", 10, "A", "G")], contigs=("chr5",))
    with pytest.raises(UsageError, match="no sites file"):
        gnomad_bundle([other], assay="exome", targets=bed, groups=("nfe",))


def test_command_writes_a_bundle_a_matching_run_accepts(tmp_path, bed, capsys):
    joint = _sites(tmp_path, "j", [("chr1", 220500, "A", "G")], keys=JOINT_KEYS)
    out = str(tmp_path / "b")
    main(["bundle", "gnomad", "--sites", joint, "--field-format", "{stat}_joint_{group}", "--groups", "nfe",
          "--assay", "exome", "--targets", bed, "--padding", "50", "--out", out])
    printed = capsys.readouterr().out
    assert "1 variants recorded" in printed and "--chroms chr1" in printed

    exp = load_provider(out)
    assert isinstance(exp, GnomadProvider) and exp.meta["has_total"]
    assert exp.variant_lookup().status("chr1", 220500, "A", "G") == 1
    assert json.load(open(f"{out}/bundle.json"))["meta"]["files"]["sites/1.sites"]["bytes"] > 0
    run_territory = Territory.from_bed(bed, 50, BUILDS["GRCh38"]).covering(["chr1"])
    check_bundle(exp.meta, run_territory)
    with pytest.raises(UsageError):
        check_bundle(exp.meta, Territory.from_bed(bed, 0, BUILDS["GRCh38"]))


def test_genome_bundle_uses_whole_covered_contigs(tmp_path):
    chr2 = _sites(tmp_path, "c2", [("chr2", 120050, "G", "A")])
    # About whole contigs, not the split: without it the denominator is all of chr2.
    exp = gnomad_bundle([chr2], groups=("nfe",), split=False)
    assert exp.meta["assay"] == "genome"
    assert exp.meta["callable_mb"] == pytest.approx(BUILDS["GRCh38"].reference_lengths["chr2"] / 1e6)


def test_weights_set_the_fallback_mix(tmp_path, bed):
    keys = (*KEYS, "AC_afr", "AN_afr", "nhomalt_afr")
    header_rows = [("chr1", 220500, "A", "G")]
    path = _sites(tmp_path, "w", header_rows, keys=keys)
    out = str(tmp_path / "w")
    main(["bundle", "gnomad", "--sites", path, "--weights", "nfe=3,afr=1", "--assay", "exome",
          "--targets", bed, "--out", out])
    assert load_provider(out).meta["weights"] == {"nfe": 0.75, "afr": 0.25}
    with pytest.raises(SystemExit):
        main(["bundle", "gnomad", "--sites", path, "--weights", "nfe", "--assay", "exome",
              "--targets", bed, "--out", out])
