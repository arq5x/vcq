from vcq.haplotype import apply_edits, matching_calls

# hg38 chr13:32357877-32357897 and chr17:43093132-43093151 (BRCA2, BRCA1).
BRCA2 = ("GGATGGCTCATACCCTCCAAT", 32357877)
BRCA1 = ("TTATTTGGTTCTGTTTTTGC", 43093132)


def test_apply_edits_replaces_reference_alleles():
    seq, start = "ACGTACGT", 101
    assert apply_edits(seq, start, [(102, "C", "T")]) == "ATGTACGT"
    assert apply_edits(seq, start, [(102, "CG", "C"), (106, "C", "CAA")]) == "ACTACAAGT"


def test_apply_edits_refuses_wrong_reference_overlap_or_edge():
    seq, start = "ACGTACGT", 101
    assert apply_edits(seq, start, [(102, "G", "T")]) is None  # REF is C
    assert apply_edits(seq, start, [(102, "CGT", "C"), (103, "G", "A")]) is None  # overlap
    assert apply_edits(seq, start, [(108, "TA", "T")]) is None  # runs off the window


def test_a_complex_allele_split_in_two_is_the_same_haplotype():
    # Control ATA>TT; the callset left-aligned and split it: CA>C plus A>T.
    seq, start = BRCA2
    calls = [(32357885, "CA", "C"), (32357888, "A", "T"), (32357880, "G", "A")]
    assert matching_calls(seq, start, (32357886, "ATA", "TT"), calls) == (calls[0], calls[1])


def test_an_indel_shifted_within_a_repeat_is_the_same_haplotype():
    # Deleting either T of a TT run gives one haplotype.
    seq, start = "GGACTTAGG", 1
    assert matching_calls(seq, start, (5, "TT", "T"), [(4, "CT", "C")]) == ((4, "CT", "C"),)


def test_a_different_allele_nearby_does_not_match():
    # Control TC>T deletes one base; the call TTC>T deletes two.
    seq, start = BRCA1
    assert matching_calls(seq, start, (43093141, "TC", "T"), [(43093140, "TTC", "T")]) is None


def test_no_match_when_the_control_reference_is_wrong():
    seq, start = BRCA2
    assert matching_calls(seq, start, (32357886, "GGG", "T"), [(32357885, "CA", "C")]) is None


def test_the_smallest_matching_set_wins():
    seq, start = "ACGTACGTAC", 1
    calls = [(3, "G", "T"), (3, "G", "T")]
    assert matching_calls(seq, start, (3, "G", "T"), calls) == ((3, "G", "T"),)
