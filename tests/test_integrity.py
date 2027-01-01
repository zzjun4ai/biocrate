import gzip

import pytest

from biocrate import core, data, io, metrics, molecule, pocket, protein


@pytest.mark.parametrize("convert", [io.fasta_to_phylip, io.fasta_to_stockholm, io.fasta_to_nexus])
def test_alignment_failure_keeps_destination(tmp_path, convert):
    src, dst = tmp_path / "in.fa", tmp_path / "out"
    io.write_fasta(src, {"a": "AC", "b": "A"})
    dst.write_bytes(b"keep")
    with pytest.raises(ValueError):
        convert(src, dst)
    assert dst.read_bytes() == b"keep"


def test_protein_embl(tmp_path):
    src, dst = tmp_path / "in.fa.gz", tmp_path / "out.embl.gz"
    io.write_fasta(src, {"protein": "MPEPTIDE"})
    io.fasta_to_embl(src, dst, molecule_type="protein")
    assert b"PROTEIN; ; UNC; 8 AA." in gzip.decompress(dst.read_bytes())
    with pytest.raises(ValueError):
        io.fasta_to_embl(src, dst, molecule_type="DNA")


@pytest.mark.parametrize("write", [io.write_csv, io.write_tsv])
def test_marker_collision_after_string_conversion(tmp_path, write):
    dst = tmp_path / "table"
    dst.write_bytes(b"keep")
    with pytest.raises(ValueError, match="Null marker"):
        write(dst, [{"x": 0}, {"x": None}], columns=["x"], null_value="0")
    assert dst.read_bytes() == b"keep"


def test_roles_after_conversion(tmp_path):
    src, cif, dst = tmp_path / "in.pdb", tmp_path / "out.cif.gz", tmp_path / "out.pdb"
    src.write_text("""\
SEQRES   1 X    2  ALA PJE
ATOM      1  CA  ALA X  12       1.000   0.000   0.000  1.00 10.00           C
HETATM    2  CA  PJE X  13       4.000   0.000   0.000  1.00 10.00           C
TER       3      PJE X  13
HETATM    4  CA  ORN X  15       3.000   0.000   0.000  1.00 20.00           C
END
""")
    io.pdb_to_mmcif(src, cif)
    io.mmcif_to_pdb(cif, dst)
    for path in (src, cif, dst):
        assert protein.extract_sequences(path) == {"X": "AX"}
        assert pocket.list_ligands(path) == [("X", ("H_ORN", 15, " "))]
    assert [r["observed_index"] for r in protein.read_residue_numbering(cif)] == [0, 1, None]


def test_numeric_safety():
    for size in (1e100, 1e-200):
        x = [size, 2 * size, 3 * size]
        assert metrics.pearsonr(x, x) == pytest.approx(1)
    for indices in ([-1, 1], [0, 0], [0, 2], [False, 1]):
        with pytest.raises(ValueError):
            core.one_hot_encode("A", dict(zip("AB", indices)))


def test_strict_smiles():
    pytest.importorskip("rdkit")
    for s in ("", " ", "CCO CCO", "CCO\nCCO"):
        assert molecule.mol_from_smiles(s) is None
        assert molecule.canonicalize_smiles(s) is None
        assert molecule.molecular_properties(s) == (None,) * 5


def test_sequence_aware_splits():
    pairs = [("a", "1"), ("b", "2"), ("c", "3"), ("d", "4")]
    sequences = dict(a="MA", b="ma ", c="MK", d="ME")
    splits, _ = data.split_double_cold_three_way(pairs, sequences=sequences)
    old = {"train": [0, 2], "test": [1, 3]}
    assert data.audit_pair_split(pairs, old, sequences=sequences)["overlaps"][0]["enzymes"] == ["a"]
    for part in [*splits.values(), *data.split_double_cold(pairs, sequences=sequences)]:
        assert (0 in part) == (1 in part)


def test_sdf_stereo_and_source_conformers(tmp_path):
    Chem = pytest.importorskip("rdkit.Chem")
    from rdkit.Chem import rdDepictor

    molecules = [Chem.MolFromSmiles(s) for s in (
        "C(C1=C2C(=C3[C@@H](O1)NC4=NC(=NC(=O)C4=N3)N)S[Mo@-](=O)(S2)O)OP(=O)(O)O",
        "Cc1c(c2n3c1C=C4C(=C(C5=Cc6c(c(c7n6[Fe@]3(N45)N8C(=C7)C(=C(C8=C2)CCC(=O)O)C)C=C)C)C=C)C)C",
        "N[C@@H](C)C(=O)O",
    )]
    rdDepictor.Compute2DCoords(molecules[-1])
    original = molecules[-1].GetConformer().GetPositions()
    out = tmp_path / "stereo.sdf.gz"
    io.write_sdf(out, molecules)
    restored = io.read_sdf(out)
    assert len(restored) == len(molecules)
    for before, after in zip(molecules, restored):
        assert Chem.MolToSmiles(before) == Chem.MolToSmiles(after)
        assert Chem.MolToInchiKey(before) == Chem.MolToInchiKey(after)
        assert not before.HasProp("BIOCRATE_STEREO_V1")
    assert restored[-1].GetConformer().GetPositions() == pytest.approx(original, abs=1e-4)


def test_sdf_failure_keeps_destination(tmp_path):
    Chem = pytest.importorskip("rdkit.Chem")
    dst = tmp_path / "out.sdf"
    dst.write_bytes(b"keep")
    mol = Chem.MolFromSmiles("CCO")
    mol.SetProp("BIOCRATE_STEREO_V1", "user data")
    with pytest.raises(ValueError, match="Reserved"):
        io.write_sdf(dst, [Chem.MolFromSmiles("CO"), mol])
    assert dst.read_bytes() == b"keep"


def test_openbabel_bad_second_record(tmp_path):
    pybel = pytest.importorskip("openbabel.pybel")
    source, dest = tmp_path / "source.sdf.gz", tmp_path / "dest.mol2"
    io.write_text(source, pybel.readstring("smi", "CCO").write("sdf") + "broken\n$$$$\n")
    dest.write_bytes(b"keep")
    with pytest.raises(ValueError, match="record 2"):
        io.sdf_to_mol2(source, dest)
    assert dest.read_bytes() == b"keep"
