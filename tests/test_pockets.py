from dataclasses import replace

import numpy as np
import pytest

from biocrate import io, pocket, protein

# Numbers deliberately overlap across chains. One protein residue lacks CA.
PDB = """\
ATOM      1  CA  ALA A   1      -1.000   0.000   0.000  1.00 20.00           C
ATOM      2  CA AGLY A   1A      2.000   0.000   0.000  0.70 21.00           C
ATOM      3  CA BGLY A   1A     20.000   0.000   0.000  0.30 22.00           C
ATOM      4  O   SER B   1       2.000   1.000   0.000  1.00 20.00           O
ATOM      5  CA  VAL B  10      21.000   0.000   0.000  1.00 20.00           C
HETATM    6  O   HOH A   3       2.000   1.000   0.000  1.00 20.00           O
HETATM    7  C1  LIG C   4       2.000   0.000   0.000  1.00 20.00           C
HETATM    8  H1  LIG C   4      -1.000   0.000   0.000  1.00 20.00           H
HETATM    9  C1  LIG C   4A     21.000   0.000   0.000  1.00 20.00           C
END
"""
A, G, S, V = ("A", (" ", 1, " ")), ("A", (" ", 1, "A")), ("B", (" ", 1, " ")), ("B", (" ", 10, " "))
L1, L2 = ("C", ("H_LIG", 4, " ")), ("C", ("H_LIG", 4, "A"))


@pytest.fixture
def source(tmp_path):
    path = tmp_path / "example.pdb"
    path.write_text(PDB)
    return path


def test_extract_geometry_and_json(source, tmp_path):
    structure = io.read_structure(source)
    assert pocket.list_ligands(structure) == [L1, L2]
    left, right = pocket.extract_ligand_pockets(structure, "LIG", 1)
    assert (tuple(left), tuple(right)) == ((G, S), (V,))
    assert left.ligand_id == L1 and right.ligand_id == L2
    assert left == pocket.extract_ligand_pocket(source, L1, 1)
    assert pocket.get_residue_distances(structure, left) == {G: 0, S: 1}
    assert pocket.get_ligand_contacts(structure, left, 0.5) == {G: 0}
    np.testing.assert_array_equal(pocket.get_atom_coordinates(structure, left), [[2, 0, 0], [2, 1, 0]])
    np.testing.assert_array_equal(pocket.get_ca_coordinates(structure, left), [[2, 0, 0]])
    assert pocket.get_centroid(structure, left).tolist() == [2, 0.5, 0]
    assert [point.tolist() for point in pocket.get_bounding_box(structure, left)] == [[2, 0, 0], [2, 1, 0]]
    assert pocket.get_radius(structure, left) == 0.5
    assert pocket.count_residue_names(structure, left) == {"GLY": 1, "SER": 1}
    assert pocket.get_residue_names(structure, left) == {G: "GLY", S: "SER"}
    sasa = pocket.get_residue_sasa(structure, left)
    assert set(sasa) == {G, S} and all(area >= 0 for area in sasa.values())
    assert not hasattr(structure[0]["A"][G[1]], "sasa")
    path = tmp_path / "sites.jsonl.gz"
    io.write_jsonl(path, (site.to_dict() for site in (left, right)))
    assert [pocket.Pocket.from_dict(row) for row in io.iter_jsonl(path)] == [left, right]
    assert left == pocket.Pocket.from_dict(left.to_dict())
    assert left.structure_id == "example" and left.model_id == 0
    assert io.read_structure(source, structure_id="other").id == "other"


def test_set_operations_shape_and_mapping(source, tmp_path):
    structure = io.read_structure(source)
    left, right = pocket.extract_ligand_pockets(structure, radius=1)
    merged = pocket.merge_pockets([right, left, left])
    assert tuple(merged) == (V, G, S) and merged.ligand_id is None
    assert tuple(pocket.intersect_pockets(merged, left)) == (G, S)
    assert tuple(pocket.subtract_pockets(merged, left)) == (V,)
    assert pocket.get_residue_overlap(left, right)["left_fraction"] == 0
    assert [tuple(s) for s in pocket.split_by_chain(merged).values()] == [(V, S), (G,)]
    assert tuple(pocket.filter_pocket(structure, merged, residue_names=["VAL", "GLY"])) == (V, G)
    assert pocket.deduplicate_pockets([left, replace(left, source="p2rank"), right]) == [left, right]
    assert tuple(pocket.expand_pocket(structure, left, 3)) == (G, S, A)
    assert tuple(pocket.extract_site_pocket(structure, [G], 1)) == (G, S)
    centered = pocket.extract_center_pocket(structure, (2, 0, 0), 1)
    assert tuple(centered) == tuple(pocket.extract_atom_pocket(structure, [[2, 0, 0]], 1)) == tuple(left)
    center2 = pocket.extract_center_pocket(structure, (2, 1, 0), 1)
    assert pocket.get_center_distance(centered, center2) == 1
    assert pocket.get_residue_indices(structure, left) == {G: 1, S: 0}
    assert pocket.get_residue_segments(structure, merged) == {"B": [(0, 2)], "A": [(1, 2)]}
    assert pocket.map_to_sequence(structure, left, {"A": "MAG", "B": "SV"}) == {G: 2, S: 0}
    assert pocket.map_to_uniprot(structure, left, {(0, "A", 1, "A"): ("P12345", 11)}) == {G: ("P12345", 11), S: None}
    absent = ("Z", (" ", 1, " "))
    assert pocket.get_missing_residues(structure, replace(left, residue_ids=[G, absent])) == (absent,)
    with pytest.raises(ValueError, match="same structure"):
        pocket.merge_pockets([left, replace(right, model_id=1)])
    with pytest.raises(ValueError, match="different structure"):
        pocket.get_atoms(structure, replace(right, structure_id="other"))
    with pytest.raises(ValueError, match="at least one heavy atom"):
        pocket.get_centroid(structure, replace(right, residue_ids=[]))
    with pytest.raises(ValueError, match="positive"):
        pocket.extract_center_pocket(structure, (2, 0, 0), -1)

    selected = pocket.extract_structure(structure, left, include_ligand=True)
    assert len(list(selected.get_residues())) == 3
    assert selected[0]["A"][G[1]] is not structure[0]["A"][G[1]]
    assert len(selected[0]["A"][G[1]]["CA"].disordered_get_list()) == 2
    out = tmp_path / "selected.cif.gz"
    io.write_structure(out, selected)
    assert pocket.list_ligands(out) == [L1]
    assert structure[0]["A"][A[1]].resname == "ALA"


def test_external_outputs(source, tmp_path):
    structure = io.read_structure(source)
    path = tmp_path / "predictions.csv"
    path.write_text("name  , score, center_x, center_y, center_z, residue_ids\npocket1,2.5,2,0,0,A_1A B_1\n")
    first, = pocket.read_p2rank(path, structure)
    assert tuple(first) == (G, S) and first.center == (2, 0, 0) and first.score == 2.5
    path.write_text(path.read_text().replace("B_1", "X_99"))
    with pytest.raises(ValueError, match="Unresolved"):
        pocket.read_p2rank(path, structure)
    root = tmp_path / "fp_out"
    folder = root / "pockets"
    folder.mkdir(parents=True)
    (root / "fp_info.txt").write_text("Pocket 2 :\n\tScore : 0.25\n\tDruggability Score : 0.2\n")
    (folder / "pocket2_atm.pdb").write_text(PDB.splitlines()[3] + "\nEND\n")
    fp, = pocket.read_fpocket(root, source)
    assert tuple(fp) == (S,) and fp.score == 0.25
    keys = tmp_path / "keys.tsv"
    keys.write_text("chain_id\thetero_flag\tresidue_number\tinsertion_code\nA\t\t1\tA\n")
    assert tuple(pocket.read_pocket_residues(keys, source)) == (G,)
    centers = tmp_path / "centers.tsv"
    centers.write_text("pocket_id\tx\ty\tz\tradius\nc1\t2\t0\t0\t1\n")
    site, = pocket.read_pocket_centers(centers, source)
    assert tuple(site) == (G, S) and site.pocket_id == "c1"


def test_select_and_renumber(source):
    parent = io.read_structure(source)
    subset = protein.select_structure(parent, chain_ids=["A"], residue_ids=[G], atom_names=["CA"])
    assert list(subset[0].child_dict) == ["A"] and set(subset[0]["A"].child_dict) == {G[1]}
    renumbered, mapping = protein.renumber_residues(parent)
    assert mapping[0, "A", G[1]] == (" ", 2, " ")
    assert renumbered[0]["A"][2]["CA"].get_altloc() == "A"
    assert parent[0]["A"][G[1]]["CA"].get_altloc() == "A"
