from hashlib import sha256
from unittest.mock import Mock

import pytest

from biocrate import data, io, pocket, protein

from test_pockets import G, PDB


@pytest.mark.parametrize("eol", [b"\n", b"\r\n", b"\r"])
@pytest.mark.parametrize("trailing", [False, True])
def test_index_matches_streaming_fasta(tmp_path, eol, trailing):
    source = tmp_path / "mixed.fa"
    index = tmp_path / "index.json"
    rows = [b">a first", b"AC TA", b" >b", "TΓ".encode()]
    raw = eol.join(rows) + (eol if trailing else b"")
    source.write_bytes(raw)
    expected = dict(io.iter_fasta(source))
    assert expected == {"a": "ACTA", "b": "TΓ"}
    offsets = io.index_fasta(source)
    assert offsets["b"] == raw.index(b" >b")
    assert {k: io.read_indexed_fasta(source, offsets, k) for k in offsets} == expected
    io.write_file_index(index, source, format="fasta")
    with io.open_indexed_file(source, index) as records:
        assert {k: records[k] for k in offsets} == expected


def test_mixed_fasta_chunk_boundary_and_legacy_index(tmp_path, monkeypatch):
    from biocrate.io import index as index_module

    monkeypatch.setattr(index_module, "_BLOCK_SIZE", 3)
    source, index = tmp_path / "source.fa", tmp_path / "offsets.json"
    raw = b">a\r\nAC\r>b\nAT"
    source.write_bytes(raw)
    assert io.index_fasta(source) == {"a": 0, "b": 7}
    io.write_file_index(index, source, format="fasta")
    with io.open_indexed_file(source, index) as records:
        assert (records["a"], records["b"]) == ("AC", "AT")
    io.write_json(index, {"version": 1, "format": "fasta", "size": len(raw),
                          "sha256": sha256(raw).hexdigest(), "offsets": {"a": 0}})
    with pytest.raises(ValueError, match="Rebuild"):
        with io.open_indexed_file(source, index):
            pass


def test_selected_structure_preserves_coordinates_and_provenance(tmp_path):
    source = tmp_path / "complex.pdb"
    source.write_text(PDB)
    original = io.read_structure(source)
    atom = original[0]["A"][G[1]]["CA"]
    atom.disordered_select("B")
    site = pocket.extract_residue_pocket(original, [G])
    selected = protein.select_structure(original, residue_ids=[G])
    copied = selected[0]["A"][G[1]]["CA"]
    assert copied.altloc == "B" and copied.selected_child is not atom.selected_child
    copied.coord[0] = -19
    assert atom.coord[0] == 20
    assert pocket.get_residue_names(selected, site) == {G: "GLY"}

    filtered = protein.select_structure(original, atom_names=["CA"])
    assert filtered.xtra["source_sha256"] == original.xtra["source_sha256"]
    with pytest.raises(ValueError, match="residue frame"):
        pocket.get_residues(filtered, site)
    numbered, mapping = protein.renumber_residues(original, start=5)
    assert mapping[0, "A", G[1]] == (" ", 6, " ")
    with pytest.raises(ValueError, match="residue frame"):
        pocket.get_residues(numbered, site)
    own_site = pocket.extract_residue_pocket(numbered, [("A", (" ", 6, " "))])
    assert pocket.get_residues(numbered, own_site)[0].resname == "GLY"


@pytest.mark.parametrize("extension", [".pdb", ".pdb.gz", ".cif"])
def test_nonzero_model_selection_and_roundtrip(tmp_path, extension):
    source = tmp_path / "complex.pdb"
    atoms = PDB.removesuffix("END\n")
    source.write_text("MODEL        1\n" + atoms + "ENDMDL\nMODEL        4\n" + atoms + "ENDMDL\nEND\n")
    part = protein.select_structure(source, model_id=1)
    assert protein.extract_sequences(part) == {"A": "AG", "B": "SV"}
    target = tmp_path / f"selected{extension}"
    io.write_structure(target, part)
    for native in (False, True):
        recovered = io.read_structure(target, native=native)
        assert [(model.id, model.serial_num) for model in recovered] == [(0, 4)]


def test_uniprot_pinned_cache_and_resume(tmp_path, monkeypatch):
    from biocrate.data import uniprot

    first = Mock(headers={"X-UniProt-Release": "2026_04"}, json=lambda: {"primaryAccession": "P12345"})
    newer = Mock(headers={"X-UniProt-Release": "2026_05"}, json=lambda: {"results": []})
    get = Mock(side_effect=[first, newer, newer])
    monkeypatch.setattr(uniprot, "get", get)
    rows = list(data.iter_uniprot_batch(["P12345"], release="2026_04", cache_dir=tmp_path))
    cached = tmp_path / "2026_04" / "P12345.json"
    assert rows[0]["provenance"]["downloaded_at"].endswith("+00:00")
    assert rows[0]["provenance"]["release"] == "2026_04"
    assert list(data.iter_uniprot_entries(cached)) == [rows[0]["entry"]]
    assert list(data.iter_uniprot_batch(["P12345"], release="2026_04", cache_dir=tmp_path, offline=True)) == rows
    assert get.call_count == 1
    with pytest.raises(ValueError, match="Expected UniProt release"):
        list(data.iter_uniprot_batch(["P12346"], release="2026_04", cache_dir=tmp_path))
    with pytest.raises(ValueError, match="release changed"):
        list(data.iter_uniprot_pages(next_url="https://rest.uniprot.org/uniprotkb/search?cursor=next",
                                    release="2026_04"))
    broken = io.read_json(cached)
    broken["entry"]["sequence"] = "AA"
    io.write_json(cached, broken)
    with pytest.raises(ValueError, match="provenance"):
        list(data.iter_uniprot_batch(["P12345"], cache_dir=tmp_path, release="2026_04", offline=True))

    io.write_json(tmp_path / "P12345.json", {"primaryAccession": "P12345"})
    assert list(data.iter_uniprot_batch(["P12345"], cache_dir=tmp_path, offline=True))[0]["provenance"] is None


def test_rhea_sqlite_persisted_direction_and_filters(tmp_path):
    reactions, directions, smiles, xrefs = [tmp_path / name for name in ("rhea.txt", "dir.tsv", "smi.tsv", "xref.tsv")]
    reactions.write_text("ENTRY       RHEA:101\nDEFINITION  example\nEQUATION    CHEBI:1 = CHEBI:2\n"
                         "ENZYME      1.1.1.1\n///\n")
    directions.write_text("RHEA_ID_MASTER\tRHEA_ID_LR\tRHEA_ID_RL\tRHEA_ID_BI\n100\t101\t102\t103\n")
    smiles.write_text("101\tCO>>C=O\n")
    xrefs.write_text("RHEA_ID\tDIRECTION\tMASTER_ID\tID\n101\tLR\t100\tP12345\n102\tRL\t100\tP12345\n")
    snapshot = data.read_rhea_release("fixture", reactions, directions, smiles_path=smiles, uniprot_path=xrefs)
    db = tmp_path / "rhea records.sqlite"
    data.write_rhea_database(db, snapshot)
    assert data.read_rhea_database_metadata(db) == {k: snapshot[k] for k in ("release", "files")}
    assert [r["rhea_id"] for r in data.query_rhea_database(db, accession="p12345")] == ["RHEA:101", "RHEA:102"]
    row, = data.query_rhea_database(db, chebi_id=2, ec_number="1.1.1.1", accession="P12345")
    assert row["direction"] == "left_to_right" and row["smiles"] == "CO>>C=O"
    reverse, = data.query_rhea_database(db, rhea_id="RHEA:102")
    assert reverse["reaction"] is None and reverse["master_id"] == "RHEA:100"
    assert not list(data.query_rhea_database(db, ec_number="' OR 1=1"))
    corrupt = {**snapshot, "reactions": {"RHEA:101": {**row["reaction"], "equation": "bad"}}}
    with pytest.raises(ValueError):
        data.write_rhea_database(db, corrupt)
    assert next(data.query_rhea_database(db, rhea_id=101)) == row
