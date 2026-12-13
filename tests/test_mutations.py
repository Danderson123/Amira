import pysam

from amira.result_utils import get_mutations, read_fasta_sequences, reverse_complement

REFERENCE = "ACGTACGTACGTACGTACGT"
REFS = {"ref": REFERENCE}


def write_bam(tmp_path, cigar, start=0, flag=0, with_sequence=True, query="ACGT"):
    header = {"HD": {"VN": "1.6"}, "SQ": [{"SN": "ref", "LN": len(REFERENCE)}]}
    path = str(tmp_path / "test.bam")
    with pysam.AlignmentFile(path, "wb", header=header) as out:
        read = pysam.AlignedSegment()
        read.query_name = "allele"
        read.query_sequence = query if with_sequence else None
        read.flag = flag
        read.reference_id = 0
        read.reference_start = start
        read.cigarstring = cigar
        read.mapping_quality = 60
        out.write(read)
    pysam.index(path)
    return path


def mutations(tmp_path, cigar, query, start=0, flag=0, with_sequence=True):
    bam = write_bam(tmp_path, cigar, start, flag, with_sequence, query)
    return get_mutations(bam, "ref", cigar, REFS, query)


def test_no_mutations(tmp_path):
    assert mutations(tmp_path, "20=", REFERENCE) == ""


def test_substitution_uses_one_based_reference_positions(tmp_path):
    query = REFERENCE[:4] + "G" + REFERENCE[5:]  # base 5 (A) -> G
    assert mutations(tmp_path, "4=1X15=", query) == "A5G"


def test_two_substitutions(tmp_path):
    query = "T" + REFERENCE[1:9] + "A" + REFERENCE[10:]
    assert mutations(tmp_path, "1X8=1X10=", query) == "A1T,C10A"


def test_insertions_and_deletions(tmp_path):
    assert mutations(tmp_path, "6=2I14=", REFERENCE[:6] + "TT" + REFERENCE[6:]) == "6_7insTT"
    assert mutations(tmp_path, "3=3D14=", REFERENCE[:3] + REFERENCE[6:]) == "4_6delTAC"
    assert mutations(tmp_path, "3=1D16=", REFERENCE[:3] + REFERENCE[4:]) == "4delT"


def test_alignment_not_starting_at_reference_start(tmp_path):
    query = REFERENCE[5:9] + "T" + REFERENCE[10:]  # base 10 (C) -> T
    assert mutations(tmp_path, "4=1X10=", query, start=5) == "C10T"


def test_soft_clipping_is_ignored(tmp_path):
    query = "GG" + REFERENCE[:4] + "G" + REFERENCE[5:]
    assert mutations(tmp_path, "2S4=1X15=", query) == "A5G"


def test_reverse_strand_alignment_is_reverse_complemented(tmp_path):
    forward = REFERENCE[:4] + "G" + REFERENCE[5:]
    polished = reverse_complement(forward)  # the polished allele is on the opposite strand
    bam = write_bam(tmp_path, "4=1X15=", flag=16, query=polished)
    assert get_mutations(bam, "ref", "4=1X15=", REFS, polished) == "A5G"


def test_secondary_alignment_without_a_stored_sequence(tmp_path):
    # minimap2 writes secondary alignments with SEQ "*"
    query = REFERENCE[:4] + "G" + REFERENCE[5:]
    bam = write_bam(tmp_path, "4=1X15=", flag=256, with_sequence=False)
    assert get_mutations(bam, "ref", "4=1X15=", REFS, query) == "A5G"


def test_unknown_alignment_returns_na(tmp_path):
    bam = write_bam(tmp_path, "20=", query=REFERENCE)
    assert get_mutations(bam, "other", "20=", REFS, REFERENCE) == "NA"
    assert get_mutations(bam, "ref", "10=1X9=", REFS, REFERENCE) == "NA"


def test_read_fasta_sequences(tmp_path):
    path = tmp_path / "x.fasta"
    path.write_text(">a.b desc\nacg\nT\n>c\nGG\n")
    assert read_fasta_sequences(str(path)) == {"a.b": "ACGT", "c": "GG"}
