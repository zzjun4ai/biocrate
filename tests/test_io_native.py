import gzip
import json
import random
from unittest.mock import patch

import pytest

import biocrate
from biocrate import io
from biocrate._native import _C
from biocrate.io import json as json_io
from biocrate.sequence import nucleotide


@pytest.mark.parametrize("suffix", ["", ".gz"])
def test_json_and_fasta_roundtrip(tmp_path, suffix):
    fasta = tmp_path / ("example.fa" + suffix)
    path = tmp_path / ("example.json" + suffix)
    records = {"蛋白α": "MKG", "b": "ATG"}
    io.write_fasta(fasta, records)
    io.fasta_to_json(fasta, path)
    assert io.read_json(path) == records
    data = gzip.decompress(path.read_bytes()) if suffix else path.read_bytes()
    assert data == (json.dumps(records, indent=2, ensure_ascii=False) + "\n").encode()
    io.json_to_fasta(path, fasta)
    assert io.read_fasta(fasta) == records


@pytest.mark.parametrize("suffix", [".jsonl", ".jsonl.gz"])
def test_jsonl_stream(tmp_path, suffix):
    path = tmp_path / ("example" + suffix)
    records = [None, {"id": "A", "score": -0.012}, ["a\nb", 2, False]]
    for record in records:
        io.append_jsonl(path, record)
    with (gzip.open if suffix.endswith("gz") else open)(path, "ab") as f:
        f.write(b'\n{"broken":}\n')
    rows = io.iter_jsonl(path)
    assert [next(rows) for _ in records] == records
    with pytest.raises(ValueError, match="line 5"):
        next(rows)


@pytest.mark.parametrize("bad", [float("nan"), float("inf"), object()])
def test_failed_serialization_preserves_file(tmp_path, bad):
    path = tmp_path / "data.json"
    path.write_bytes(b"original")
    with pytest.raises((ValueError, TypeError)):
        io.write_json(path, {"value": bad})
    assert path.read_bytes() == b"original"


@pytest.mark.parametrize("data", [
    b"", b"[1,]", b'{"a":2,}', b'["\xff"]', b"1e400", b"NaN", b"-Infinity",
    b"01", b"-", b"1.e2", b"1e+", b"true false", b'{"x":"a\x00"}', b"[1,\v2]",
])
def test_json_rejects_malformed_data(data):
    with pytest.raises(ValueError):
        json_io._loads(data)


def test_decoder_matches_fallback():
    rng = random.Random(37)
    docs = [
        b'{"a":1,"a":2}', b'{"x":"\\ud834\\udd1e\\n"}', b"[" * 100 + b"0" + b"]" * 100,
        b'[true,false,null,{},[],-0.0,1e-9,12345678901234567890123]',
    ]
    for i in range(100):
        row = {"id": i, "score": rng.random(), "sequence": "ACTG" * i, "tag": "测试"}
        docs.append(json.dumps([row, row], ensure_ascii=False).encode())
    for data in docs:
        assert json_io._loads(data) == json.loads(data)
    if biocrate.HAS_C:
        assert _C.json_loads(docs[-1]) == json.loads(docs[-1])
        assert _C.json_loads(docs[1]) is NotImplemented


@pytest.mark.parametrize("canonical", [False, True])
def test_kmer_native_parity(canonical):
    dna = "".join(random.Random(15).choices("ACGTTACGNN", k=8000))
    for k in (1, 2, 5, 8, 10, 11):
        with patch.object(nucleotide, "_C", None):
            expected = nucleotide.count_kmers(dna, k, canonical=canonical)
        assert nucleotide.count_kmers(dna, k, canonical=canonical) == expected
        if biocrate.HAS_C and k <= 10:
            assert _C.count_kmers(dna, k, canonical) == expected
