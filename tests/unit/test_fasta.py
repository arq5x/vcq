import pytest

from vcq.scan.fasta import Fasta


@pytest.fixture
def fasta(tmp_path):
    path = tmp_path / "ref.fa"
    # chr1 has 25 bases on lines of 10; 2 has 6 on one line.
    path.write_text(">chr1 test\nACGTACGTAC\nGGGGGTTTTT\nacgta\n>2\nNNACGT\n")
    (tmp_path / "ref.fa.fai").write_text("chr1\t25\t11\t10\t11\n2\t6\t42\t6\t7\n")
    return Fasta(str(path))


def test_fetch_spans_lines_and_uppercases(fasta):
    assert fasta.fetch("chr1", 1, 4) == "ACGT"
    assert fasta.fetch("chr1", 9, 13) == "ACGGG"
    assert fasta.fetch("chr1", 20, 25) == "TACGTA"


def test_fetch_clips_to_the_contig(fasta):
    assert fasta.fetch("chr1", -3, 2) == "AC"
    assert fasta.fetch("chr1", 24, 40) == "TA"


def test_contig_names_match_with_or_without_chr(fasta):
    assert fasta.fetch("1", 1, 3) == "ACG"
    assert fasta.fetch("chr2", 3, 6) == "ACGT"
    assert fasta.fetch("chr9", 1, 3) is None


def test_missing_index_or_compressed_fasta_is_a_clear_error(tmp_path):
    plain = tmp_path / "a.fa"
    plain.write_text(">1\nACGT\n")
    with pytest.raises(ValueError, match="samtools faidx"):
        Fasta(str(plain))
    packed = tmp_path / "b.fa.gz"
    packed.write_bytes(b"\x1f\x8b\x08\x00")
    (tmp_path / "b.fa.gz.fai").write_text("1\t4\t3\t4\t5\n")
    with pytest.raises(ValueError, match="uncompressed"):
        Fasta(str(packed))
