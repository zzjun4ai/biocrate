import pytest

from biocrate import io, pocket, protein
from test_assembly_numbering import CIF


@pytest.mark.parametrize("native", [True, False])
@pytest.mark.parametrize("ext", ["pdb", "cif"])
def test_free_amino_acid_and_modified_peptide(tmp_path, native, ext):
    path = tmp_path / ("sample." + ext)
    if ext == "pdb":
        path.write_text("""\
SEQRES   1 X    3  ALA PJE GLN
ATOM      1  CA  ALA X  12       1.000   0.000   0.000  1.00 10.00           C
HETATM    2  CA  PJE X  13       4.000   0.000   0.000  1.00 10.00           C
TER       3      PJE X  13
HETATM    4  CA  GLN X  15       3.000   0.000   0.000  1.00 20.00           C
END
""")
    else:
        header = """\
loop_
_entity.id
_entity.type
1 polymer
2 non-polymer
3 branched
4 polymer
loop_
_entity_poly.entity_id
_entity_poly.type
1 polypeptide(L)
4 polyribonucleotide
loop_
_atom_site.label_entity_id
"""
        fields = CIF.split("ATOM 1")[0].replace("loop_\n", header)
        path.write_text(fields + """\
1 ATOM 1 C CA . ALA L 1 X 12 ? 1 0 0 1.0 10 3 . .
1 HETATM 2 C CA . PJE L 2 X 13 ? 4 0 0 1.0 10 3 . .
2 HETATM 4 C CA . GLN M . X 15 ? 3 0 0 1.0 20 3 . .
3 HETATM 5 C C1 . GLC N . X 16 ? 5 0 0 1.0 20 3 . .
4 HETATM 6 C C1 . PSU O 1 X 17 ? 6 0 0 1.0 20 3 . .
""")
        assert [r["observed_index"] for r in protein.read_residue_numbering(path)] == [0, 1, None, None, None]
    s = io.read_structure(path, native=native)
    ligand = ("X", ("H_GLN", 15, " "))
    peptide = ("X", ("H_PJE", 13, " "))
    assert protein.extract_sequences(s) == {"X": "AX"}
    assert pocket.list_ligands(s) == [ligand]
    assert pocket.list_ligands(protein.select_structure(s)) == [ligand]
    assert len(protein.ca_contacts(s)) == 1
    assert protein.map_residues(s[0]["X"], "AX") == {(" ", 12, " "): 0, peptide[1]: 1}
    site, = pocket.extract_ligand_pockets(s, "GLN")
    assert site.residue_ids == (("X", (" ", 12, " ")), peptide)
    both = pocket.extract_residue_pocket(s, [peptide, ligand])
    assert pocket.get_ca_coordinates(s, both).tolist() == [[4.0, 0.0, 0.0]]
    assert pocket.map_to_sequence(s, both, "AX") == {peptide: 1, ligand: None}
    assert pocket.map_to_uniprot(s, both, {(s[0].serial_num, "X", 15, ""): ("P12345", 1)})[ligand] is None
    assert pocket.get_residue_indices(s, both) == {peptide: 1, ligand: None}


def test_shared_atom_in_disordered_residue(tmp_path):
    path = tmp_path / "shared.cif"
    path.write_text(CIF.split("ATOM 1")[0] + """\
ATOM 1 N N . PRO L 1 X 22 ? 1 0 0 1.0 10 3 . .
ATOM 2 C CA A PRO L 1 X 22 ? 2 0 0 0.6 10 3 . .
ATOM 3 C CA B SER L 1 X 22 ? 3 0 0 0.4 10 3 . .
""")
    residue = io.read_structure(path)[0]["X"][22]
    assert residue.resname == "PRO" and residue["N"].altloc == " "
    assert residue.disordered_get("SER")["CA"].altloc == "B"


def test_pdb_without_seqres(tmp_path):
    path = tmp_path / "minimal.pdb"
    path.write_text("""\
HETATM    1  CA  MSE A   1       1.000   0.000   0.000  1.00 10.00           C
ATOM      2  CA  GLN A   2       4.000   0.000   0.000  1.00 10.00           C
TER       3      GLN A   2
HETATM    4  CA  GLN A   3       3.000   0.000   0.000  1.00 20.00           C
HETATM    5  CA  ORN A   4       2.000   0.000   0.000  1.00 20.00           C
END
""")
    assert protein.extract_sequences(path) == {"A": "MQ"}
    assert pocket.list_ligands(path) == [("A", ("H_GLN", 3, " ")), ("A", ("H_ORN", 4, " "))]


def test_linked_sugars_and_modified_protein(tmp_path):
    # Selected PDB records from 1B2Y. Only the connected sugars are excluded.
    path = tmp_path / "1b2y.pdb"
    path.write_text("""\
MODRES 1B2Y PCA A    1  GLN  MODIFIED RESIDUE
HETNAM     BGC BETA-D-GLUCOPYRANOSE
HETNAM   3 AC1  GLUCOPYRANOSE
LINK         O4  BGC B   1                 C1  AC1 B   2     1555   1555  1.39
HETATM    2  CA  PCA A   1      14.457  20.687  66.231  1.00 15.98           C
HETATM 3957  O4  BGC B   1      13.824   6.402  47.842  1.00 37.15           O
HETATM 3960  C1  AC1 B   2      14.999   5.810  48.300  1.00 15.49           C
END
""")
    assert len(protein.extract_sequence(path, "A")) == 1
    assert pocket.list_ligands(path) == []
