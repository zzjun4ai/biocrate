import pytest

from biocrate.sequence import nucleotide, qc


def test_kmers():
    assert nucleotide.count_kmers(" aaac\nnGTt", 2) == {"AA": 2, "AC": 1, "GT": 1, "TT": 1}
    assert nucleotide.count_kmers("AAACNGTT", 2, canonical=True) == {"AA": 3, "AC": 2}
    assert nucleotide.count_kmers("ATAT", 2, canonical=True) == {"AT": 2, "TA": 1}
    assert nucleotide.count_kmers("AT", 3) == {}
    assert nucleotide.count_kmers("NN", 1) == {}
    for k in (0, -1, True, 1.5):
        with pytest.raises(ValueError):
            nucleotide.count_kmers("A", k)
    with pytest.raises(ValueError):
        nucleotide.count_kmers("AU", 2)


def test_nucleic_acids():
    assert nucleotide.transcribe(" AtGn") == "AUGN"
    assert nucleotide.back_transcribe("augn") == "ATGN"
    assert nucleotide.six_frame_translation("ATGTAATAG") == {
        1: "M**", 2: "CN", 3: "VI", -1: "LLH", -2: "YY", -3: "IT",
    }
    assert set(nucleotide.six_frame_translation("A").values()) == {""}
    assert nucleotide.six_frame_translation("TGA", table=2)[1] == "W"


def test_fastq_wrapped_and_gzip(tmp_path):
    path = tmp_path / "example.fastq"
    path.write_bytes(b"@a first\nAC\nT\n+\n!5\n?\n@b\nN\n+\n@\n")
    assert list(qc.iter_fastq(path)) == [("a", "ACT", "!5?"), ("b", "N", "@")]
    out = tmp_path / "example.fastq.gz"
    qc.write_fastq(out, qc.iter_fastq(path, full_header=True))
    assert list(qc.iter_fastq(out, full_header=True))[0] == ("a first", "ACT", "!5?")
    assert qc.fastq_stats(path=out) == {
        "reads": 2, "bases": 4, "mean_length": 2, "mean_phred": 20.25,
        "q20_fraction": 0.75, "q30_fraction": 0.5,
    }


@pytest.mark.parametrize("data", [b"", b"@x\nAC\n+\n!\n", b"@x\nA\n+\n\x7f\n", b"@\nA\n+\n!\n"])
def test_invalid_fastq(tmp_path, data):
    path = tmp_path / "reads.fq"
    path.write_bytes(data)
    with pytest.raises(ValueError):
        qc.fastq_stats(path)


def test_assembly():
    assert qc.assembly_stats(iter([2, 3, 5, 5, 5])) == {
        "total_length": 20, "longest": 5, "contigs": 5, "n50": 5, "l50": 2,
    }
    assert qc.assembly_stats([4, 3, 2])["n50"] == 3
    for lengths in ([], [1, 0], [1, True], [1, 1.0]):
        with pytest.raises(ValueError):
            qc.assembly_stats(lengths)
