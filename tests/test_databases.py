"""Offline checks with small excerpts following public export formats."""

import gzip
import json
from unittest.mock import Mock

import pytest

from biocrate import data


def test_rhea_local_exports(tmp_path):
    path = tmp_path / "rhea-reactions.txt.gz"
    path.write_bytes(gzip.compress(
        b"ENTRY       RHEA:12345\nDEFINITION  A = B\nEQUATION    2 CHEBI:1 + CHEBI:2,CHEBI:3 = CHEBI:4\n"
        b"ENZYME      1.1.1.1\n            1.1.1.2\n///\n"
        b"ENTRY       RHEA:12346\nDEFINITION  B => A\nEQUATION    CHEBI:4 => CHEBI:1\n///\n"))
    first, second = data.iter_rhea_reactions(path)
    assert first["ec_numbers"] == ["1.1.1.1", "1.1.1.2"]
    assert second["ec_numbers"] == [] and second["rhea_id"] == "RHEA:12346"
    parts = data.parse_rhea_equation(first["equation"])
    assert parts["left"][0]["coefficient"] == 2
    assert parts["left"][1]["chebi_ids"] == ["CHEBI:2", "CHEBI:3"]
    assert parts["right"][0]["chebi_ids"] == ["CHEBI:4"]
    assert data.parse_rhea_equation("CHEBI:1 <=> CHEBI:2")["arrow"] == "<=>"
    with pytest.raises(ValueError):
        data.parse_rhea_equation("A + B")
    path.write_bytes(gzip.compress(b"ENTRY       RHEA:12345\n"))
    with pytest.raises(ValueError, match="Truncated"):
        list(data.iter_rhea_reactions(path))

    tsv = tmp_path / "rhea.tsv"
    tsv.write_text("RHEA_ID_MASTER\tRHEA_ID_LR\tRHEA_ID_RL\tRHEA_ID_BI\n23444\t23445\t23446\t23447\n")
    row, = data.iter_rhea_directions(tsv)
    assert row["master"] == "RHEA:23444" and row["right_to_left"] == "RHEA:23446"
    tsv.write_text("10001\tCO>>C=O\n")
    assert list(data.iter_rhea_smiles(tsv)) == [("RHEA:10001", "CO>>C=O")]


def test_sifts_model_chain_and_insertion(tmp_path):
    path = tmp_path / "complex.cif"
    fields = ["pdbx_PDB_model_num", "auth_asym_id", "auth_seq_id", "pdbx_PDB_ins_code",
              "pdbx_sifts_xref_db_acc", "pdbx_sifts_xref_db_num"]
    path.write_text("data_example\nloop_\n" + "".join("_atom_site." + x + "\n" for x in fields)
                    + "1 A 5 ? P00338 2\n1 A 5 ? P00338 2\n1 A 5 A P00338 3\n2 A 6 ? . .\n#\n")
    assert data.read_residue_mapping(path) == {(1, "A", 5, ""): ("P00338", 2), (1, "A", 5, "A"): ("P00338", 3)}


def test_kinetics_exports(tmp_path):
    path = tmp_path / "brenda.json"
    records = {"1.1.1.27": {"name": "LDH"}}
    path.write_text(json.dumps({"data": records}))
    assert data.read_brenda_enzymes(path) == records
    path = tmp_path / "kinetics.tsv"
    path.write_text("EntryID\tpH\tUnit\n1\t7.2\tmM\n")
    assert list(data.iter_sabio_kinetics(path)) == [{"EntryID": "1", "pH": "7.2", "Unit": "mM"}]
    path.write_text("<html>unexpected page</html>")
    with pytest.raises(ValueError):
        list(data.iter_sabio_kinetics(path))


def test_rcsb_author_chain_matching(monkeypatch):
    from biocrate.data import structures

    fasta = ">1ABC_1|Chains A, B[auth X]|Name\nMA\n>1ABC_2|Chain AA|Name\nMD\n"
    monkeypatch.setattr(structures, "fetch_rcsb_fasta", lambda pdb: fasta)
    assert data.fetch_rcsb_chain_fasta("1abc", "X").endswith("MA\n")
    assert data.fetch_rcsb_chain_fasta("1abc", "AA").endswith("MD\n")
    with pytest.raises(KeyError):
        data.fetch_rcsb_chain_fasta("1abc", "B")


def test_database_responses(monkeypatch):
    requests = pytest.importorskip("requests")
    response = Mock(status_code=200)
    get = Mock(return_value=response)
    monkeypatch.setattr(requests, "get", get)
    response.json.return_value = {"default_structure": {"smiles": "O"}}
    assert data.fetch_chebi_smiles("CHEBI:15377") == "O"
    assert get.call_args.args[0].endswith("/15377/")
    response.json.return_value = {"default_structure": None}
    assert data.fetch_chebi_smiles(15377) is None
    response.json.return_value = [{"residue_sequences": [{"uniprot_id": "P56868"}]}, {"residue_sequences": []}]
    assert len(data.fetch_catalytic_residues("p56868")) == 1
    response.json.side_effect = [{"next": "https://example.org/2", "results": [1]}, {"next": None, "results": [2]}]
    assert data.fetch_interpro_entries("P00338") == [1, 2]
    response.raise_for_status.side_effect = requests.HTTPError("404")
    with pytest.raises(requests.HTTPError):
        data.fetch_uniprot_info("P00338")
    with pytest.raises(ValueError):
        data.fetch_rhea_reaction("CHEBI:1")
