"""Exercise public functions not reached by the domain tests."""

import gzip
from pathlib import Path
from unittest.mock import Mock

import pytest

from biocrate import data, io, metrics, protein

from test_pockets import PDB


def test_structure_provider_adapters(monkeypatch, tmp_path):
    from biocrate.data import scope, structures

    monkeypatch.chdir(tmp_path)
    response = Mock(content=b"data_1TIM\n", text=">1TIM_1|Chains A|demo\nMA\n")
    monkeypatch.setattr(structures, "get", Mock(return_value=response))
    assert data.download_rcsb_cif("1TIM") == "1tim.cif"
    assert Path("1tim.cif").read_bytes() == response.content
    assert data.fetch_rcsb_fasta("1tim").splitlines()[1] == "MA"
    response.json.return_value = {"chem_comp": {"id": "ATP"}}
    assert data.fetch_rcsb_ligand_info("ATP")["chem_comp"]["id"] == "ATP"
    response.json.return_value = [{"entryId": "AF-P00338-F1"}]
    assert data.fetch_alphafold_predictions("P00338")[0]["entryId"] == "AF-P00338-F1"
    response.text = """data_1TIM
loop_
_atom_site.pdbx_PDB_model_num
_atom_site.auth_asym_id
_atom_site.auth_seq_id
_atom_site.pdbx_PDB_ins_code
_atom_site.pdbx_sifts_xref_db_acc
_atom_site.pdbx_sifts_xref_db_num
1 A 5 A P00338 2
"""
    assert data.fetch_residue_mapping("1tim") == {(1, "A", 5, "A"): ("P00338", 2)}

    scope_get = Mock(return_value=Mock(content=PDB.encode()))
    monkeypatch.setattr(scope, "get", scope_get)
    assert data.download_scope("1TIM") == "1tim.pdb"
    assert scope_get.call_args.args[0].endswith("/releases/2.08/pdb/1tim/coordinates")
    assert Path("1tim.pdb").read_text() == PDB
    scope_get.return_value.content = b"<html>not a PDB</html>"
    with pytest.raises(ValueError, match="coordinates"):
        data.download_scope("1TIM")
    assert Path("1tim.pdb").read_text() == PDB


def test_reaction_and_protein_provider_adapters(monkeypatch):
    from biocrate.data import compounds, enzymes, rhea, uniprot

    record = b"ENTRY       RHEA:100\nDEFINITION  example\nEQUATION    CHEBI:1 = CHEBI:2\n///\n"
    directions = b"RHEA_ID_MASTER\tRHEA_ID_LR\tRHEA_ID_RL\tRHEA_ID_BI\n100\t101\t102\t103\n"
    response = Mock(side_effect=lambda url: Mock(content=gzip.compress(record) if url.endswith(".gz") else directions))
    monkeypatch.setattr(rhea, "get", response)
    assert data.fetch_rhea_directions(102)["right_to_left"] == "RHEA:102"
    assert data.fetch_rhea_participants("RHEA:100")["right"] == [{"coefficient": 1, "chebi_ids": ["CHEBI:2"]}]

    response = Mock(text="ENTRY       R00001\n")
    monkeypatch.setattr(enzymes, "get", Mock(return_value=response))
    assert data.fetch_kegg_reaction("R00001").strip().endswith("R00001")
    with pytest.raises(ValueError):
        data.fetch_kegg_reaction("C00001")

    molecule = {"CID": 702, "IUPACName": "ethanol"}
    response.json.return_value = {"PropertyTable": {"Properties": [molecule]}}
    get = Mock(return_value=response)
    monkeypatch.setattr(compounds, "get", get)
    assert data.fetch_pubchem_compound("CID:702") == molecule
    assert data.fetch_iupac_name("CCO") == "ethanol"
    assert get.call_args.kwargs == {"smiles": "CCO"}

    monkeypatch.setattr(uniprot, "get", get)
    response.json.return_value = {"results": [{"uniParcId": "UPI0000000001"}]}
    assert data.fetch_uniparc_info("P00338")["uniparc_id"] == "UPI0000000001"
    response.json.return_value = {"uniParcId": "UPI0000000001", "sequence": {"value": "MA"}}
    assert data.fetch_uniparc_info("UPI0000000001", include_sequence=True)["sequence"] == "MA"
    response.json.return_value = {"comments": [{"commentType": "CATALYTIC ACTIVITY",
                                               "reaction": {"name": "example", "ecNumber": "1.1.1.1"}}]}
    assert data.fetch_uniprot_reactions("P00338")[0]["ec_number"] == "1.1.1.1"


def test_embl_lmdb_and_structure_filtering(tmp_path):
    from Bio import SeqIO

    fasta, embl = tmp_path / "seqs.fa", tmp_path / "seqs.embl"
    io.write_fasta(fasta, {"short": "ACGT"})
    io.fasta_to_embl(fasta, embl)
    assert str(SeqIO.read(embl, "embl").seq) == "ACGT"

    database = tmp_path / "data.lmdb"
    io.write_lmdb(database, {"02": "b", "01": "a"}, map_size_gib=0.01)
    assert list(io.iter_lmdb(database)) == ["a", "b"]

    path, dry, polymer = (tmp_path / name for name in ("source.pdb", "dry.pdb", "polymer.pdb"))
    path.write_text(PDB)
    protein.remove_solvent(path, dry)
    protein.remove_hetatm(path, polymer)
    assert {r.resname for r in io.read_structure(dry).get_residues()} == {"ALA", "GLY", "SER", "VAL", "LIG"}
    assert {r.resname for r in io.read_structure(polymer).get_residues()} == {"ALA", "GLY", "SER", "VAL"}


def test_openbabel_conversion_roundtrip(tmp_path):
    pybel = pytest.importorskip("openbabel.pybel")
    sdf, mol2, restored = (tmp_path / name for name in ("ethanol.sdf", "ethanol.mol2", "restored.sdf"))
    pybel.readstring("smi", "CCO").write("sdf", str(sdf))
    io.sdf_to_mol2(sdf, mol2)
    io.mol2_to_sdf(mol2, restored)
    before = [a.atomicnum for a in next(pybel.readfile("sdf", str(sdf))).atoms]
    after = [a.atomicnum for a in next(pybel.readfile("sdf", str(restored))).atoms]
    assert sorted(after) == sorted(before) == [6, 6, 8]


def test_recall_and_specificity_distinguish_denominators():
    y_true, y_pred = [1, 1, 1, 0, 0], [1, 0, 0, 1, 0]
    assert metrics.recall_score(y_true, y_pred) == pytest.approx(1 / 3)
    assert metrics.specificity_score(y_true, y_pred) == pytest.approx(1 / 2)
    assert metrics.recall_score([0], [0], zero_division=1) == 1
    assert metrics.specificity_score([1], [1], zero_division=1) == 1
