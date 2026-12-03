"""End to end: --reference lets controls match variants written differently (decision 0024)."""

import json
import random

import pytest

from vcq.api import run

# hg38 chr13:32357877-32357897 at 1001-1021 of a random contig.
SNIPPET = "GGATGGCTCATACCCTCCAAT"


@pytest.fixture
def files(tmp_path):
    rng = random.Random(3)
    seq = "".join(rng.choice("ACGT") for _ in range(1000)) + SNIPPET + "".join(rng.choice("ACGT") for _ in range(979))
    fasta = tmp_path / "ref.fa"
    lines = [seq[i:i + 60] for i in range(0, len(seq), 60)]
    fasta.write_text(">chr1\n" + "\n".join(lines) + "\n")
    (tmp_path / "ref.fa.fai").write_text(f"chr1\t{len(seq)}\t6\t60\t61\n")

    def ref(pos, n=1):
        return seq[pos - 1:pos - 1 + n]

    samples = ["s0", "s1", "s2"]
    header = [
        "##fileformat=VCFv4.2",
        f"##contig=<ID=chr1,length={len(seq)}>",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples),
    ]
    records = [
        # s0 carries ATA>TT at 1010, written as CA>C at 1009 plus A>T at 1012.
        (1009, "CA", "C", ["0/1:16,20", "0/0:30,0", "0/0:30,0"]),
        (1012, "A", "T", ["0/1:16,20", "0/0:30,0", "0/0:30,0"]),
        # s1 carries C>T at 1009; its control says C>A.
        (1009, "C", "T", ["0/0:30,0", "0/1:20,10", "0/0:30,0"]),
    ]
    # Filler SNVs away from the controls, so the run has something to measure.
    for pos in range(100, 900, 40):
        alt = "A" if ref(pos) != "A" else "G"
        records.append((pos, ref(pos), alt, ["0/1:10,10", "0/0:20,0", "1/1:0,20"]))
    body = [
        f"chr1\t{pos}\t.\t{r}\t{a}\t50\tPASS\t.\tGT:AD\t" + "\t".join(gts)
        for pos, r, a, gts in sorted(records)
    ]
    vcf = tmp_path / "x.vcf"
    vcf.write_text("\n".join(header + body) + "\n")
    controls = tmp_path / "controls.tsv"
    controls.write_text(
        "sample\tchrom\tpos\tref\talt\n"
        "s0\tchr1\t1010\tATA\tTT\n"
        "s1\tchr1\t1009\tC\tA\n"
        f"s2\tchr1\t1010\t{'G' if ref(1010) != 'G' else 'C'}\tT\n"
    )
    return {"vcf": str(vcf), "fasta": str(fasta), "controls": str(controls)}


def statuses(result):
    est = next(e for e in result.estimates if e.estimator == "controls")
    return est, [r["status"] for r in est.details["table"]]


def test_reference_matches_a_split_allele_and_sets_aside_a_wrong_control(files, tmp_path):
    result = run(files["vcf"], build="sim", controls=files["controls"], reference=files["fasta"], peddy=False)
    est, status = statuses(result)
    assert status == ["detected, different representation", "site absent", "reference differs"]
    assert est.details["table"][0]["matched_as"] == "1009 CA>C; 1012 A>T"
    assert est.details["table"][1]["nearby"] == "1009 C>T 0/1 (20,10)"
    assert est.n == 2
    result.write(str(tmp_path / "out"))
    saved = json.load(open(tmp_path / "out" / "report.json"))
    assert saved["meta"]["reference"] == files["fasta"]
    tsv = open(tmp_path / "out" / "controls.tsv").read().splitlines()
    assert "matched_as" in tsv[0] and "nearby" in tsv[0]


def test_without_reference_alleles_match_exactly(files):
    result = run(files["vcf"], build="sim", controls=files["controls"], peddy=False)
    _, status = statuses(result)
    assert status == ["site absent", "site absent", "site absent"]
    assert result.meta["reference"] is None
