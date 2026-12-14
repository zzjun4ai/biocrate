import pytest
from Bio.Data import IUPACData

from biocrate import enzyme, sequence
from biocrate.core import constants
from biocrate.enzyme.classification import EC_CLASS_NAMES
from biocrate.protein._cif import WATER_RESIDUE_NAMES, _residue_key
from biocrate.protein.structure import DEFAULT_SOLVENT_RESIDUE_NAMES


def test_standard_sequence_constants_agree_with_biopython():
    assert set(constants.DNA_BASES) == set(IUPACData.unambiguous_dna_letters)
    assert set(constants.RNA_BASES) == set(IUPACData.unambiguous_rna_letters)
    for molecule_type, alphabet, reference in (
        ("DNA", constants.DNA_IUPAC_ALPHABET, IUPACData.ambiguous_dna_letters),
        ("RNA", constants.RNA_IUPAC_ALPHABET, IUPACData.ambiguous_rna_letters),
        ("protein", constants.STANDARD_AMINO_ACIDS, IUPACData.protein_letters),
    ):
        assert set(alphabet) == set(reference)
        assert sequence.normalize_sequence(alphabet.lower(), molecule_type) == alphabet
    expected = {name.upper(): letter for name, letter in IUPACData.protein_letters_3to1.items()}
    assert constants.AMINO_ACID_3_TO_1 == expected
    assert constants.AMINO_ACID_1_TO_3 == {letter: name for name, letter in expected.items()}


def test_structure_and_enzyme_constants_preserve_domain_behavior():
    assert constants.PROTEIN_BACKBONE_ATOM_NAMES == ("N", "CA", "C", "O")
    assert constants.HYDROGEN_ELEMENT_SYMBOLS == {"H", "D"}
    assert WATER_RESIDUE_NAMES < DEFAULT_SOLVENT_RESIDUE_NAMES
    assert _residue_key("A", "HOH", "1", "", "HETATM") == ("A", ("W", 1, " "))
    assert _residue_key("A", "GOL", "2", "", "HETATM") == ("A", ("H_GOL", 2, " "))
    assert set(EC_CLASS_NAMES) == set(range(1, 8))
    for number, name in EC_CLASS_NAMES.items():
        assert enzyme.ec_class_name(f"{number}.1.1.1") == name
    assert enzyme.convert_kcat(3600, "h^-1") == 1
    assert enzyme.convert_concentration(1, "µM", "nM") == pytest.approx(1000)
