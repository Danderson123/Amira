import subprocess

import pytest

from amira import result_utils


@pytest.fixture
def patched(monkeypatch, tmp_path):
    """Stub out everything in compare_reads_to_references except the Racon / matching logic."""
    out = tmp_path / "out"
    out.mkdir()
    monkeypatch.setattr(result_utils, "create_output_dir", lambda d, a: str(out))
    monkeypatch.setattr(result_utils, "prepare_reference_sequences", lambda *a, **k: None)
    monkeypatch.setattr(result_utils, "map_reads", lambda *a, **k: "x.bam")
    monkeypatch.setattr(
        result_utils, "get_ref_allele_pileups", lambda *a, **k: ({"g.a1": (0, 9)}, {"g.a1": 1.0})
    )
    monkeypatch.setattr(result_utils, "get_allele_sequence", lambda *a, **k: "A" * 10)
    monkeypatch.setattr(result_utils.os, "remove", lambda *a, **k: None)
    return out


def run(out):
    return result_utils.compare_reads_to_references(
        "tmp/g_1.fastq.gz", str(out), {}, "racon", None, {}, True, "minimap2", 0.9, 0.9, "samtools"
    )


VALID = (True, [("g.a1", 1.0, 10, 1.0, "10=", [(7, 10)])], {"r1"})


def test_racon_crash_returns_empty_result(monkeypatch, patched):
    monkeypatch.setattr(result_utils, "get_closest_allele", lambda *a, **k: VALID)

    def crash(*a, **k):
        raise subprocess.CalledProcessError(139, "racon")

    monkeypatch.setattr(result_utils, "racon_one_iteration", crash)
    result = run(patched)
    assert result["Determinant name"] == ""
    assert result["Amira allele"] == "g_1"
    assert result["Number of reads used for polishing"] == 1


def test_empty_polished_file_returns_empty_result(monkeypatch, patched):
    monkeypatch.setattr(result_utils, "get_closest_allele", lambda *a, **k: VALID)

    def empty_output(*a, **k):
        (patched / "04.polished_sequence.fasta").write_text("")

    monkeypatch.setattr(result_utils, "racon_one_iteration", empty_output)
    assert run(patched)["Determinant name"] == ""


def test_polished_sequence_matching_nothing_returns_empty_result(monkeypatch, patched):
    calls = iter([VALID, (False, [], set())])
    monkeypatch.setattr(result_utils, "get_closest_allele", lambda *a, **k: next(calls))

    def polish(*a, **k):
        (patched / "04.polished_sequence.fasta").write_text(">g.a1\nACGT\n")

    monkeypatch.setattr(result_utils, "racon_one_iteration", polish)
    assert run(patched)["Determinant name"] == ""
