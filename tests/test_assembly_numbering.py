import numpy as np
import pytest

from biocrate import io, pocket, protein

from test_pockets import PDB


CIF = """\
data_example
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.auth_asym_id
_atom_site.auth_seq_id
_atom_site.pdbx_PDB_ins_code
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.occupancy
_atom_site.B_iso_or_equiv
_atom_site.pdbx_PDB_model_num
_atom_site.pdbx_sifts_xref_db_acc
_atom_site.pdbx_sifts_xref_db_num
ATOM 1 C CA A ALA L 1 X 12 A 1 0 0 0.7 10 3 P12345 20
ATOM 2 C CA B ALA L 1 X 12 A 2 0 0 0.3 20 3 P12345 21
ATOM 3 C CA . ALA L 2 X 13 ? 4 0 0 1.0 10 3 . .
HETATM 4 C C1 . LIG M . X 15 ? 10 1 0 1.0 20 3 . .
#
loop_
_pdbx_poly_seq_scheme.asym_id
_pdbx_poly_seq_scheme.seq_id
_pdbx_poly_seq_scheme.mon_id
_pdbx_poly_seq_scheme.pdb_strand_id
_pdbx_poly_seq_scheme.pdb_seq_num
_pdbx_poly_seq_scheme.pdb_ins_code
L 1 ALA X 12 A
L 2 ALA X 13 .
L 3 ALA X 14 .
L 4 ALA X ? .
#
loop_
_pdbx_struct_oper_list.id
_pdbx_struct_oper_list.matrix[1][1]
_pdbx_struct_oper_list.matrix[1][2]
_pdbx_struct_oper_list.matrix[1][3]
_pdbx_struct_oper_list.matrix[2][1]
_pdbx_struct_oper_list.matrix[2][2]
_pdbx_struct_oper_list.matrix[2][3]
_pdbx_struct_oper_list.matrix[3][1]
_pdbx_struct_oper_list.matrix[3][2]
_pdbx_struct_oper_list.matrix[3][3]
_pdbx_struct_oper_list.vector[1]
_pdbx_struct_oper_list.vector[2]
_pdbx_struct_oper_list.vector[3]
1 0 -1 0 1 0 0 0 0 1 10 0 0
2 1 0 0 0 1 0 0 0 1 1 0 0
3 1 0 0 0 1 0 0 0 1 0 0 0
#
loop_
_pdbx_struct_assembly_gen.assembly_id
_pdbx_struct_assembly_gen.oper_expression
_pdbx_struct_assembly_gen.asym_id_list
1 '(1)(2-3)' L
1 3 M
2 3 L
#
"""


@pytest.fixture
def cif_file(tmp_path):
    path = tmp_path / "assembly.cif.gz"
    io.write_text(path, CIF)
    return path


def test_biological_assembly_operator_order_and_all_altlocs(cif_file):
    structure, chains = protein.read_biological_assembly(cif_file, "1")
    assert [m.serial_num for m in structure] == [3]
    assert chains["L_1"]["operations"] == ("1", "2")
    assert chains["M_3"]["author_chain_ids"] == ("X",)
    atom = structure[0]["L_1"][(" ", 12, "A")]["CA"]
    np.testing.assert_array_equal(atom.disordered_get("A").coord, [10, 2, 0])
    np.testing.assert_array_equal(atom.disordered_get("B").coord, [10, 3, 0])
    np.testing.assert_array_equal(structure[0]["L_2"][(" ", 12, "A")]["CA"].coord, [10, 1, 0])
    site, = pocket.extract_ligand_pockets(structure, "LIG", 1.5)
    assert site.assembly_id == "1" and site.altloc_policy == "biopython_selected"
    assert site.source_sha256 == io.file_sha256(cif_file)
    assert dict(site.contact_distances) == {("L_1", (" ", 12, "A")): 1, ("L_2", (" ", 12, "A")): 0}
    assert pocket.map_to_uniprot(structure, site, {(3, "X", 12, "A"): ("P12345", 20)}) == {
        key: ("P12345", 20) for key in site
    }
    numbering = pocket.get_residue_numbering(structure, site, protein.read_residue_numbering(cif_file))
    assert all(rows[0]["uniprot_status"] == "ambiguous_mapping" for rows in numbering.values())
    with pytest.raises(ValueError, match="assembly"):
        pocket.get_residues(io.read_structure(cif_file), site)


def test_residue_numbering_records_missing_and_ambiguous_positions(cif_file):
    rows = protein.read_residue_numbering(cif_file, reference_sequences={"X": "AAA"})
    a, b, ligand, unobserved, unknown = rows
    assert a["residue_key"] == ("X", (" ", 12, "A"))
    assert a["label_asym_id"] == "L" and a["label_seq_id"] == 1 and a["observed_index"] == 0
    assert a["uniprot_candidates"] == (("P12345", 20), ("P12345", 21))
    assert a["uniprot_status"] == "ambiguous_mapping"
    assert a["reference_status"] == "ambiguous_alignment" and a["reference_index"] is None
    assert b["uniprot_status"] == "missing_mapping"
    assert ligand["observed_index"] is None and ligand["residue_key"][1][0] == "H_LIG"
    assert unobserved["residue_key"] == ("X", (" ", 14, " "))
    assert unobserved["uniprot_status"] == "missing_coordinates" and unknown["residue_key"] is None
    exact = protein.read_residue_numbering(cif_file, reference_sequences={"X": "AA"})
    assert [r["reference_index"] for r in exact[:2]] == [0, 1]
    limited = protein.read_residue_numbering(cif_file, reference_sequences={"X": "AAA"}, max_alignments=1)
    assert limited[0]["reference_status"] == "alignment_limit"


def test_persisted_pocket_rejects_same_id_updated_coordinates(tmp_path):
    path = tmp_path / "example.pdb"
    path.write_text(PDB)
    site = pocket.extract_ligand_pockets(path, "LIG", 2)[0]
    record = tmp_path / "site.json"
    io.write_json(record, site.to_dict())
    restored = pocket.Pocket.from_dict(io.read_json(record))
    assert restored == site
    modified = PDB.replace("  21.000", "  22.000")
    assert modified != PDB
    path.write_text(modified)
    with pytest.raises(ValueError, match="checksum"):
        pocket.get_residues(path, restored)


def test_dense_and_kdtree_neighborhoods_match(tmp_path):
    path = tmp_path / "search.pdb"
    path.write_text(PDB)
    structure = io.read_structure(path)
    centers = [(2., 0., 0.), (-2., 0., 1.), (21., 1., 0.)]
    scan = pocket.extract_center_pockets(structure, centers, 1.5, backend="scan")
    tree = pocket.extract_center_pockets(structure, centers, 1.5, backend="kdtree")
    for left, right in zip(scan, tree):
        assert left.residue_ids == right.residue_ids
        assert dict(left.contact_distances) == pytest.approx(dict(right.contact_distances))
    scan = pocket.extract_ligand_pockets(structure, "LIG", 1, backend="scan")
    tree = pocket.extract_ligand_pockets(structure, "LIG", 1, backend="kdtree")
    assert scan == tree



def test_assembly_rotates_anisotropic_displacement():
    from unittest.mock import Mock

    from biocrate.protein.assembly import _transform_atom

    atom = Mock()
    atom.get_anisou.return_value = np.array([1, 0.2, 0, 4, 0, 9], dtype="f")
    _transform_atom(atom, np.array([[0, 1, 0], [-1, 0, 0], [0, 0, 1]]), np.zeros(3))
    np.testing.assert_allclose(atom.set_anisou.call_args.args[0], [4, -0.2, 0, 1, 0, 9])
