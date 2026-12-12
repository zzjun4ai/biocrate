import gzip

import pytest

from biocrate import data, io, sequence
from biocrate.data import rhea
from biocrate.sequence import analysis, qc


@pytest.mark.parametrize("fmt", ["csv", "tsv"])
@pytest.mark.parametrize("suffix", ["", ".gz"])
def test_table_roundtrip_and_failed_write(tmp_path, fmt, suffix):
    path = tmp_path / ("rows." + fmt + suffix)
    write, read = getattr(io, "write_" + fmt), getattr(io, "iter_" + fmt)
    rows = [{"id": "001", "text": 'A,B\t"C"\nD'}, {"id": "002", "text": ""}]
    write(path, iter(rows), columns=["id", "text"])
    assert list(read(path)) == rows
    with pytest.raises(ValueError, match="Record 2"):
        write(path, [rows[0], {"id": "002", "other": "bad"}], columns=["id", "text"])
    assert list(read(path)) == rows
    write(path, [], columns=["id", "text"])
    assert list(read(path)) == []


def test_bad_header_and_width(tmp_path):
    path = tmp_path / "table.tsv"
    for text in ("id\tid\n", "id\t\n", "id\tx\nabc\n", "id\tx\nabc\td\te\n"):
        path.write_text(text)
        with pytest.raises(ValueError):
            list(io.iter_tsv(path))
    path.write_bytes(b"\xef\xbb\xbfid\tx\n001\t3\n")
    assert list(io.iter_tsv(path)) == [{"id": "001", "x": "3"}]


def test_uniprot_inputs_and_pairs(tmp_path):
    one = {"primaryAccession": "P00338", "comments": [
        {"commentType": "CATALYTIC ACTIVITY", "reaction": {"name": "A = B", "reactionCrossReferences": [
            {"database": "Rhea", "id": "RHEA:23444"}]}},
        {"commentType": "CATALYTIC ACTIVITY", "reaction": {"name": "C = D"}},
    ]}
    two = {"primaryAccession": "P12345"}
    path = tmp_path / "records.json.gz"
    for doc in (one, [one, two], {"results": [one, two]}):
        io.write_json(path, doc)
        assert data.build_enzyme_reaction_pairs(data.iter_uniprot_entries(path)) == [("P00338", "RHEA:23444")]
    stream = tmp_path / "entries.jsonl.gz"
    io.write_jsonl(stream, [one, two])
    a, b = data.iter_uniprot_reactions(data.iter_uniprot_entries(stream))
    assert a["accession"] == "P00338" and a["rhea_ids"] == ["RHEA:23444"]
    assert b["equation"] == "C = D" and not b["rhea_ids"]
    io.write_jsonl(stream, [one, {}])
    with pytest.raises(ValueError, match="record 2"):
        list(data.iter_uniprot_entries(stream))


def test_pair_processing():
    pairs = [("e1", "r1"), ("e2", "r1"), ("e2", "r2"), ("e1", "r1")]
    assert data.deduplicate_pairs(iter(pairs)) == pairs[:3]
    assert data.deduplicate_pairs(pairs, enzyme_ids={"e1": "a", "e2": "a"},
                                  reaction_ids={"r1": "b", "r2": "b"}) == [("a", "b")]
    with pytest.raises(ValueError, match="mapped"):
        data.deduplicate_pairs(pairs, enzyme_ids={"e1": None})
    with pytest.raises(KeyError):
        data.deduplicate_pairs(pairs, reaction_ids={"r1": "r"})
    assert data.group_by_enzyme(pairs)["e2"] == {"r1", "r2"}
    assert data.group_by_reaction(pairs)["r1"] == {"e1", "e2"}
    assert data.pair_overlap(pairs, [("e1", "r2")]) == {"enzymes": {"e1"}, "reactions": {"r2"}, "pairs": set()}
    for row in [("", "R"), ("E", None), "AB", ("x", "y", "z")]:
        with pytest.raises(ValueError, match="row 1"):
            data.deduplicate_pairs([row])


def test_connected_split():
    pairs = [("A", "X"), ("B", "Y"), ("A", "Y"), ("B", "Y"), ("X", "A"), ("C", "Z")]
    train, test = data.split_double_cold(iter(pairs), seed=3)
    assert (train, test) == data.split_double_cold(pairs, seed=3)
    assert train and test and sorted(train + test) == list(range(len(pairs)))
    overlap = data.pair_overlap((pairs[i] for i in train), (pairs[i] for i in test))
    assert not any(overlap.values())
    with pytest.raises(ValueError, match="connected"):
        data.split_double_cold(pairs[:4])
    assert all(len(x) == 1 for x in data.split_double_cold([("X", "Y"), ("Y", "X")]))


def test_reaction_audit():
    pytest.importorskip("rdkit")
    records = [("a", "CO>>C=O"), ("b", "OC>>C=O"), ("c", "CC>>"), ("a", "CO>>C=O"), ("", "invalid")]
    rows = list(data.iter_reaction_audit(iter(records)))
    assert [r["status"] for r in rows] == ["ok", "duplicate_reaction", "invalid_reaction", "duplicate_id", "invalid_id"]
    assert rows[1]["representative"] == "a" and rows[2]["row"] == 3
    assert rows[2]["error"] and rows[2]["smiles"] == "CC>>"


HEADER = "RHEA_ID\tDIRECTION\tMASTER_ID\tID\n"


def test_exact_rhea_join(tmp_path, monkeypatch):
    refs = tmp_path / "pairs.tsv.gz"
    refs.write_bytes(gzip.compress((HEADER + "10000\tUN\t10000\tP1\n10001\tLR\t10000\tP1\n"
                                    "10002\tRL\t10000\tP2\n10003\tBI\t10000\tP3\n").encode()))
    path = tmp_path / "smiles.tsv"
    path.write_text("10001\tCCO>>CC=O\n")
    result = list(data.iter_rhea_enzyme_reactions(refs, path))
    assert [row["smiles"] for row in result] == [None, "CCO>>CC=O", None, None]
    assert result[2]["accession"] == "P2" and result[2]["master_id"] == "RHEA:10000"
    monkeypatch.setattr(rhea, "_C", None)
    assert list(data.iter_rhea_enzyme_reactions(refs, path)) == result
    path.write_text("10001\tA>>B\n10001\tB>>A\n")
    with pytest.raises(ValueError, match="conflicting"):
        list(data.iter_rhea_enzyme_reactions(refs, path))
    path.write_text("CHEBI:15377\tO\n")
    assert list(data.iter_rhea_chebi_smiles(path)) == [("CHEBI:15377", "O")]


@pytest.mark.parametrize("line", ["10000\tUN\t10001\tp", "1\tLR\t1\tp", "1\tbad\t1\tp",
                                  "01\tUN\t01\tp", "1\tUN\t1\t ", "1\tUN\t1", "1\tUN\t1\tp\tq"])
def test_rhea_rejects_invalid_rows(tmp_path, line):
    path = tmp_path / "map.tsv"
    path.write_text(HEADER + line)
    with pytest.raises(ValueError, match="line 2"):
        list(data.iter_rhea_cross_references(path))


def test_equation_native_parity(monkeypatch):
    examples = [f"{coeff}CHEBI:1 + CHEBI:2 {arrow} CHEBI:3" for coeff in ("", "10 ", "n ", "123456789 ")
                for arrow in ("=>", "=", "<=>")]
    examples += [" CHEBI:2 = CHEBI:1,CHEBI:4 ", "CHEBI:1 =>", "CHEBI:1 = CHEBI:2 = CHEBI:3"]
    examples += [examples[0][:i] for i in range(len(examples[0]))]

    def results():
        for item in examples:
            try:
                yield data.parse_rhea_equation(item)
            except ValueError as exc:
                yield str(exc)

    expected = list(results())
    monkeypatch.setattr(rhea, "_C", None)
    assert list(results()) == expected


def test_normalize_and_fastq_paths(tmp_path, monkeypatch):
    assert sequence.normalize_sequence("mkt\nv ", "protein") == "MKTV"
    assert sequence.normalize_sequence(" \tacgtn ") == "ACGTN"
    assert sequence.normalize_sequence("au\u2003gc", "RNA") == "AUGC"
    path = tmp_path / "reads.fastq.gz"
    io.write_fastq(path, [("id", "ACGTN", "!45?~")])
    result = qc.fastq_stats(path)
    assert result["q20_fraction"] == 3 / 5 and result["q30_fraction"] == 2 / 5
    monkeypatch.setattr(qc, "_C", None)
    assert qc.fastq_stats(path) == result
    for backend in (analysis._C, None):
        monkeypatch.setattr(analysis, "_C", backend)
        for symbol in map(chr, range(128)):
            value = "a" + symbol
            if symbol.isspace() or symbol.upper() in "ACGTRYSWKMBDHVN":
                assert sequence.normalize_sequence(value) == value.strip().upper()
            else:
                with pytest.raises(ValueError):
                    sequence.normalize_sequence(value)
