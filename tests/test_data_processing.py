import gzip

import pytest

from biocrate import data, enzyme, io, molecule, reaction, sequence
from biocrate.sequence import qc


def test_sequence_editing_and_quality(tmp_path):
    assert sequence.clean_sequence(" X-Uo* ", remove_gaps=True, remove_terminal_stop=True) == ("XUO", (1, 3, 4))
    assert sequence.ambiguous_positions("AU NY", molecule_type="RNA") == [2, 3]
    assert sequence.extract_interval("ACGTA", 1, 4, strand="-") == "ACG"
    assert sequence.parse_substitution(" a1g ") == ("A", 1, "G")
    assert sequence.apply_substitutions("AGX", ["A1G", "X3S"]) == "GGS"
    assert sequence.sequence_substitutions("AGX", "GGS") == ["A1G", "X3S"]
    for modifications in (["K1V"], ["A1G", "A1K"], ["A0G"]):
        with pytest.raises(ValueError):
            sequence.apply_substitutions("AGX", modifications)
    left, right, output = [tmp_path / f"{i}.fq.gz" for i in range(3)]
    io.write_fastq(left, [("a/1", "AATT", "!II!"), ("b/1", "NNCG", "IIII")])
    io.write_fastq(right, [("a/2", "AATT", "IIII"), ("b/2", "NNCG", "IIII")])
    assert len(list(qc.iter_paired_fastq(left, right))) == 2
    assert qc.filter_fastq(left, output, min_length=2, max_n_fraction=0.3, min_phred=20) == {
        "kept": 1, "too_short": 0, "too_many_n": 1
    }
    assert list(io.iter_fastq(output)) == [("a/1", "AT", "II")]
    io.write_fastq(right, [("a/2", "AA", "II")])
    with pytest.raises(ValueError, match="record 2"):
        list(qc.iter_paired_fastq(left, right))


def test_atomic_and_gzip(tmp_path):
    def faulty():
        yield "first", "AC"
        raise RuntimeError("incomplete")

    path = tmp_path / "seq.fa.gz"
    io.write_fasta(path, {"old": "AG"})
    with pytest.raises(RuntimeError, match="incomplete"):
        io.write_fasta(path, faulty())
    assert io.read_fasta(path) == {"old": "AG"}
    text = tmp_path / "plain.txt.gz"
    io.write_lines(text, (" x\t", "\ty "))
    assert io.read_lines(text) == [" x\t", "\ty "]
    assert gzip.decompress(text.read_bytes()) == b" x\t\n\ty \n"
    datafile = tmp_path / "value.pkl.gz"
    io.write_pickle(datafile, {1, "A"})
    assert datafile.read_bytes().startswith(b"\x1f\x8b") and io.read_pickle(datafile) == {1, "A"}
    path = tmp_path / "records.jsonl.gz"
    path.write_bytes(gzip.compress(b'{"id":1}'))
    io.append_jsonl_many(path, ({"id": i} for i in (2, 3)))
    assert [r["id"] for r in io.iter_jsonl(path)] == [1, 2, 3]
    path.write_bytes(gzip.compress(b""))
    io.append_jsonl_many(path, [1, 2])
    assert list(io.iter_jsonl(path)) == [1, 2]


def test_indexes_and_tables(tmp_path):
    fasta = tmp_path / "seq.fa"
    fasta.write_bytes(">a full\r\nAC G\r\n>\u03b2\r\nTT\n".encode())
    idx = io.index_fasta(fasta)
    assert io.read_indexed_fasta(fasta, idx, "a") == "ACG"
    assert io.read_indexed_fasta(fasta, idx, "\u03b2") == "TT"
    with pytest.raises(ValueError, match="does not match"):
        io.read_indexed_fasta(fasta, {"a": idx["\u03b2"]}, "a")
    jsonl = tmp_path / "rows.jsonl"
    jsonl.write_bytes(b"1\n\n\t\n{\"id\":2}\n")
    idx = io.index_jsonl(jsonl)
    assert idx == [0, 5] and io.read_indexed_jsonl(jsonl, idx, 1) == {"id": 2}
    tsv = tmp_path / "rows.tsv"
    rows = [{"id": "004", "text": "a\tb\nc"}, {"id": "000", "text": None}, {"id": "016", "text": ""}]
    io.write_tsv(tsv, rows, columns=["id", "text"], null_value="\\N")
    assert list(io.iter_tsv(tsv, null_value="\\N")) == rows
    assert list(io.iter_tsv(tsv, columns=["id"])) == [{"id": r["id"]} for r in rows]
    with pytest.raises(ValueError, match="Null marker"):
        io.write_tsv(tsv, [{"id": "A", "text": "\\N"}], columns=["id", "text"], null_value="\\N")
    assert list(io.iter_tsv(tsv, null_value="\\N")) == rows


def test_lmdb_preserves_keys_and_rolls_back(tmp_path):
    pytest.importorskip("lmdb")
    path = tmp_path / "missing"
    with pytest.raises(FileNotFoundError):
        list(io.iter_lmdb_items(path))
    assert not path.exists()
    io.write_lmdb(path, {2: "two", "10": "ten", "\u03b1": {"record": 1}}, map_size_gib=.01)
    assert list(io.iter_lmdb_items(path)) == [("10", "ten"), ("2", "two"), ("\u03b1", {"record": 1})]
    assert io.read_lmdb_many(path, [2, "10", 2]) == ["two", "ten", "two"]
    with pytest.raises(ValueError, match="Duplicate LMDB key"):
        io.write_lmdb(path, {2: "new", "2": "conflict"}, map_size_gib=.01)
    assert io.read_lmdb(path, 2) == "two"
    with pytest.raises(KeyError):
        io.read_lmdb(path, "not found")


def test_sdf_record_identity_and_properties(tmp_path):
    Chem = pytest.importorskip("rdkit.Chem")

    c = Chem.MolFromSmiles("CCO")
    c.SetProp("origin", "row 1")
    out = tmp_path / "records.sdf.gz"
    io.write_sdf(out, [c])
    assert io.read_sdf(out)[0].GetProp("origin") == "row 1"
    block = gzip.decompress(out.read_bytes())
    out.write_bytes(gzip.compress(block + b"broken\nline\n$$$$\n" + block))
    parsed = list(io.iter_sdf(out))
    assert [(i, x is not None) for i, x in parsed] == [(1, True), (2, False), (3, True)]
    with pytest.raises(ValueError, match="SDF record 2"):
        io.read_sdf(out)


def test_audits_and_split(tmp_path):
    left = [{"k": ""}, {"k": "c"}, {"k": "c"}, {"k": "x"}]
    right = [{"n": "c"}, {"n": "c"}, {"n": "z"}]
    results = data.audit_join(left, right, left_key="k", right_key="n")
    assert results["left_missing"] == [0] and results["left_unmatched"] == [3]
    assert results["right_unmatched"] == [2] and results["many_to_many"] == ["c"]
    assert results["joined_rows"] == 4 and results["matched_left_rows"] == 2
    assert data.profile_table(left, columns=["k"]) == {
        "rows": 4, "columns": {"k": {"nulls": 1, "distinct": 2, "unique_rows": 1}},
    }
    assert list(data.iter_batches(range(5), 2)) == [[0, 1], [2, 3], [4]]
    groups = ["a", "b", "b", "c"]
    parts = data.split_groups_three_way(groups)
    assert sorted(sum(parts.values(), [])) == list(range(4))
    assert all((1 in part) == (2 in part) for part in parts.values())
    rec = data.parse_uniprot_header(">sp|P12345|DEMO_X Some protein OS=Species name OX=1 SV=2")
    assert rec["organism"] == "Species name" and rec["accession"] == "P12345"

    tx, dx, sx = [tmp_path / name for name in ("reactions.txt", "directions.tsv", "smiles.tsv")]
    tx.write_text("ENTRY       RHEA:100\nDEFINITION  example\nEQUATION    CHEBI:2 = 2 CHEBI:3\nENZYME      1.1.1.1\n///\n")
    dx.write_text("RHEA_ID_MASTER\tRHEA_ID_LR\tRHEA_ID_RL\tRHEA_ID_BI\n100\t101\t102\t103\n")
    sx.write_text("101\tCO>>C=O\n")
    index = data.build_rhea_index(tx, dx, smiles_path=sx)
    assert index["by_chebi"] == {"CHEBI:2": ["RHEA:100"], "CHEBI:3": ["RHEA:100"]}
    assert index["directions"]["RHEA:102"] == ("RHEA:100", "right_to_left")
    assert "RHEA:100" not in index["smiles"]


def test_molecule_reaction_and_kinetics():
    pytest.importorskip("rdkit")
    assert molecule.fragment_smiles("CCO.[Na+]") == ["CCO", "[Na+]"]
    rows = list(molecule.iter_smiles_audit([("a", "bad"), ("a", "OCC")]))
    assert rows[0]["error"] and len(rows[1]["inchi_key"]) == 27
    assert reaction.replace_reaction_components("CO>>CO", reactants=["CCO", "O"]) == "CCO.O>>CO"
    assert reaction.inspect_reaction("CO>>C=O")["mapping"] == "absent"
    assert reaction.inspect_reaction("CO>>C=O")["balance"]["element_difference"] == {"H": -2}
    assert reaction.inspect_reaction("*>>*")["balance"]["balanced"] is None
    assert reaction.inspect_reaction("[CH3:1]O>>[CH3:2]O")["mapping"] == "invalid"
    assert not reaction.inspect_reaction("CC>>")["syntax_valid"]
    item = {"parameter": "Km", "value": "1-2", "unit": "mM", "pH": 6.5, "substrate": "S"}
    norm = enzyme.normalize_kinetic_measurement(item)
    assert norm["normalized_value"] == (0.001, 0.002) and norm["qualifier"] == "range" and norm["pH"] == 6.5
    assert enzyme.normalize_kinetic_measurement({"parameter": "kcat", "value": "<=60", "unit": "min^-1"})[
        "normalized_value"] == 1
    activity = {"evidence": [{"evidenceCode": "ECO:0000269"}], "rhea_ids": ["RHEA:100"]}
    assert enzyme.filter_catalytic_activities([activity], evidence_code="ECO:0000269") == [activity]



def test_parquet_and_shards(tmp_path):
    pytest.importorskip("pyarrow")
    pd = pytest.importorskip("pandas")
    source = pd.DataFrame({"id": ["010", "002"], "value": pd.array([1, None], dtype="Int64")})
    path = tmp_path / "sample.parquet"
    io.write_parquet(path, source)
    pd.testing.assert_frame_equal(io.read_parquet(path), source)
    assert io.read_parquet(path, columns=["id"])["id"].tolist() == ["010", "002"]
    paths = data.write_jsonl_shards(tmp_path / "shards", ({"id": i} for i in range(5)), size=2)
    assert len(paths) == 3
    assert [row["id"] for path in paths for row in io.iter_jsonl(path)] == list(range(5))


def test_batch_cache_and_recoverable_http_error(monkeypatch, tmp_path):
    from requests import HTTPError, Response
    from unittest.mock import Mock

    from biocrate.data import uniprot

    calls = []
    def mock(url):
        accession = url.rsplit("/", 1)[1].removesuffix(".json")
        calls.append(accession)
        if accession == "P12346":
            response = Response()
            response.status_code = 404
            raise HTTPError(response=response)
        return Mock(headers={"X-UniProt-Release": "2026_04"},
                    json=lambda: {"primaryAccession": accession})

    monkeypatch.setattr(uniprot, "get", mock)
    values = list(data.iter_uniprot_batch(["p12345", "P12346", "X", "P12345"], cache_dir=tmp_path))
    assert [r["status_code"] for r in values] == [200, 404, None]
    assert list(data.iter_uniprot_batch(["P12345"], cache_dir=tmp_path)) == [values[0]]
    assert calls == ["P12345", "P12346"]


def test_fasta_native_chunks_and_fallback(tmp_path, monkeypatch):
    from biocrate.io import fasta

    if fasta._C is None:
        pytest.skip("native extension unavailable")
    large = "GATTACA" * 90_000
    values = (
        "  >head desc\r\nAA\tC\r\n" + ">x\r\n" + large + "\r\n"
        + ">caf\u00e9 long\nTT\n>last\n\r\n",
        ">one\n" + "A" * (512 * 1024 - 8) + "\n>two\n"
        + "G" * 600000 + "\n>two\nA\n>thr\u00e9e\t trailing\n G \t AC\n",
        ">one\rAAA\r>two\rGGA\r",
    )
    for i, value in enumerate(values):
        path = tmp_path / ("seq" + str(i) + ".fa.gz")
        path.write_bytes(gzip.compress(value.encode()))
        parsed = list(io.iter_fasta(path, full_header=True))
        with monkeypatch.context() as patch:
            patch.setattr(fasta, "_C", None)
            assert list(io.iter_fasta(path, full_header=True)) == parsed
    path = tmp_path / "bad.fa"
    path.write_text(">good\n" + "A" * 520000 + "\n>next\nAC\n> \n")
    with pytest.raises(ValueError, match="Empty FASTA header at line 5"):
        list(io.iter_fasta(path))



def test_uniprot_pagination_resume(monkeypatch):
    from unittest.mock import Mock

    from biocrate.data import uniprot

    next_url = "https://rest.uniprot.org/uniprotkb/search?cursor=cursor&format=json"
    first = Mock(links={"next": {"url": next_url}}, headers={"X-UniProt-Release": "2026_01"})
    first.json.return_value = {"results": [{"primaryAccession": "P12345"}]}
    last = Mock(links={}, headers={"X-UniProt-Release": "2026_01"})
    last.json.return_value = {"results": [{"primaryAccession": "P12346"}]}
    get = Mock(side_effect=[first, last, last])
    monkeypatch.setattr(uniprot, "get", get)
    pages = list(data.iter_uniprot_pages("reviewed:true", page_size=1))
    assert pages[0]["next_url"] == next_url and pages[0]["release"] == "2026_01"
    assert list(data.iter_uniprot_pages(next_url=pages[0]["next_url"])) == pages[1:]
    assert get.call_args.args == (next_url,)
