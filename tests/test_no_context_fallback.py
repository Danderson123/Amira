from amira.__main__ import has_genomic_context

AMR = {"blaTEM", "dfrA1"}


def test_context_present():
    reads = {f"r{i}": ["+a", "+b", "+blaTEM", "-c"] for i in range(10)}
    assert has_genomic_context(reads, AMR)


def test_no_context_when_reads_only_have_amr_gene():
    reads = {f"r{i}": ["+blaTEM"] for i in range(50)}
    reads["r_long"] = ["+a", "+b", "+blaTEM"]
    assert not has_genomic_context(reads, AMR)


def test_two_gene_reads_are_not_context():
    reads = {f"r{i}": ["+a", "+dfrA1"] for i in range(20)}
    assert not has_genomic_context(reads, AMR)


def test_reads_without_amr_genes_are_ignored():
    reads = {f"r{i}": ["+a", "+b", "+c"] for i in range(20)}
    reads["r_amr"] = ["+blaTEM"]
    assert not has_genomic_context(reads, AMR)


def test_no_amr_reads_at_all():
    assert not has_genomic_context({"r": ["+a", "+b", "+c"]}, AMR)
