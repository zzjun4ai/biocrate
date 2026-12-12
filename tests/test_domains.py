import gzip

import pytest

from biocrate import data, io, metrics, molecule, pocket, protein, reaction

PDB = """\
ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 20.00           C
ATOM      2  CA  GLY A   1A      3.000   0.000   0.000  1.00 20.00           C
ATOM      3  CA  VAL A   4      14.000   0.000   0.000  1.00 20.00           C
HETATM    4  O   HOH A   6       4.000   1.000   0.000  1.00 20.00           O
HETATM    5  C1  LIG B  12       3.000   1.000   0.000  1.00 20.00           C
END
"""


def test_observed_chain_and_contacts(tmp_path):
    path = tmp_path / "model.pdb.gz"
    path.write_bytes(gzip.compress(PDB.encode()))
    structure = io.read_structure(path)
    model = structure[0]
    chain = model["A"]
    a, g, v = (" ", 1, " "), (" ", 1, "A"), (" ", 4, " ")
    assert protein.chain_sequence(chain) == "AGV"
    assert protein.map_residues(chain, "MAGSV") == {a: 1, g: 2, v: 4}
    assert protein.map_residues(chain, "AV") == {a: 0, g: None, v: 1}
    assert protein.ca_contacts(model, 3) == [(("A", a), ("A", g), 3.0)]
    assert protein.ca_contacts(model, 2) == []
    assert pocket.extract_ligand_pockets(path, "LIG", 2)[0].residue_ids == (("A", g),)
    with pytest.raises(ValueError):
        protein.ca_contacts(model, float("nan"))
    cif = tmp_path / "model.cif"
    io.write_structure(cif, structure)
    assert protein.extract_sequences(cif) == {"A": "AGV"}
    compressed = tmp_path / "model.mmcif.gz"
    io.pdb_to_mmcif(path, compressed)
    out = tmp_path / "roundtrip.pdb.gz"
    io.mmcif_to_pdb(compressed, out)
    assert protein.extract_sequence(out, chain_id="A") == "AGV"
    custom = tmp_path / "coordinates.ent"
    io.mmcif_to_pdb(cif, custom)
    io.pdb_to_fasta(custom, tmp_path / "custom.fa")
    assert io.read_fasta(tmp_path / "custom.fa") == {"A": "AGV"}
    assert protein.extract_sequences(path) == {"A": "AGV"}
    assert protein.extract_sequence(structure, chain_id="A") == "AGV"
    assert protein.ca_contacts(structure, 3) == protein.ca_contacts(model, 3)
    assert pocket.extract_ligand_pockets(structure, ligand_name="LIG", radius=2)[0].residue_ids == (("A", g),)
    fasta = tmp_path / "observed.fa.gz"
    io.pdb_to_fasta(path, fasta)
    assert io.read_fasta(fasta) == {"A": "AGV"}
    io.mmcif_to_fasta(compressed, fasta)
    assert io.read_fasta(fasta) == {"A": "AGV"}
    io.write_structure(out, structure)
    assert protein.extract_sequences(io.read_structure(out)) == {"A": "AGV"}


def test_reaction_components():
    assert reaction.split_reaction("CC.CC>O>CCCC") == (["CC", "CC"], ["O"], ["CCCC"])
    assert reaction.split_reaction("CO>>C=O") == (["CO"], [], ["C=O"])
    for invalid in ("", "A>B", "A>>>B", "C..C>>CC", "C>>", ">>C", "A> >B"):
        with pytest.raises(ValueError):
            reaction.split_reaction(invalid)


def test_molecules():
    pytest.importorskip("rdkit")
    assert molecule.molecular_properties("CCO")[2] == "C2H6O"
    assert molecule.morgan_fingerprint("C", n_bits=512).GetNumBits() == 512
    assert molecule.tanimoto_similarity("CCO", "OCC") == 1
    assert 0 <= molecule.tanimoto_similarity("CO", "CCO") < 1
    with pytest.raises(ValueError):
        molecule.morgan_fingerprint("")


def test_mapped_changes():
    pytest.importorskip("rdkit")
    assert reaction.bond_changes("[CH3:1][OH:2]>>[CH2:1]=[O:2]") == {(1, 2): (1.0, 2.0)}
    assert reaction.bond_changes("[CH3:1][Cl:2].[OH-:3]>>[CH3:1][OH:3].[Cl-:2]") == {
        (1, 2): (1.0, 0.0), (1, 3): (0.0, 1.0)
    }
    for invalid in ("CO>>C=O", "[CH4:1]>>[OH2:1]", "[CH3:1][OH:1]>>[CH2:1]=[O:2]"):
        with pytest.raises(ValueError):
            reaction.bond_changes(invalid)


def test_retrieval_multi_positive_and_ties():
    labels = [[1, 0, 1], [0, 1, 0]]
    scores = [[0.5, 1, 0.5], [1, 2, 3]]
    assert metrics.evaluate_retrieval(labels, scores, k=2) == pytest.approx({
        "hit_rate@2": 1, "recall@2": 0.75, "mrr": 0.5, "map": 13 / 24,
    })
    assert metrics.evaluate_retrieval([[1, 0]], [[0.5, 0.5]], k=1)["hit_rate@1"] == 1
    assert metrics.evaluate_retrieval(labels, scores, k=10)["recall@10"] == 1


@pytest.mark.parametrize("labels,scores,k", [
    ([], [], 2), ([[0]], [[1]], 1), ([[1.5]], [[1]], 1), ([[1]], [[float("nan")]], 1),
    ([[1]], [[2, 3]], 2), ([[1]], [[1]], 0),
])
def test_retrieval_invalid(labels, scores, k):
    with pytest.raises(ValueError):
        metrics.evaluate_retrieval(labels, scores, k=k)


def test_dedup_and_group_split():
    records = [("a", " At g"), ("b", "ATG"), ("c", "CAT"), ("d", "ATG")]
    unique, mapping = data.deduplicate_sequences(iter(records))
    assert unique == {"a": "ATG", "c": "CAT"}
    assert mapping == {"a": "a", "b": "a", "c": "c", "d": "a"}
    groups = list(mapping.values())
    train, test = data.group_split(groups)
    assert sorted(train + test) == list(range(len(groups)))
    assert {groups[i] for i in train}.isdisjoint(groups[i] for i in test)
    assert (train, test) == data.group_split(iter(groups))
    assert sorted(map(len, (train, test))) == [1, 3]
    for invalid in ([("a", "A"), ("a", "T")], [("a", " ")]):
        with pytest.raises(ValueError):
            data.deduplicate_sequences(invalid)
    for invalid in ([], ["a", "a"], ["a", ""]):
        with pytest.raises(ValueError):
            data.group_split(invalid)
