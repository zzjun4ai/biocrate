from types import MappingProxyType

MAP_SIZE = 1073741824


def atomic_number(symbol):
    import periodictable

    return periodictable.elements.symbol(symbol[:1].upper() + symbol[1:].lower()).number


def atomic_mass(symbol):
    import periodictable

    return periodictable.elements.symbol(symbol[:1].upper() + symbol[1:].lower()).mass


DNA_BASES = "ACGT"
RNA_BASES = "ACGU"
DNA_IUPAC_ALPHABET = DNA_BASES + "RYSWKMBDHVN"
RNA_IUPAC_ALPHABET = RNA_BASES + "RYSWKMBDHVN"
PROTEIN_BACKBONE_ATOM_NAMES = ("N", "CA", "C", "O")
HYDROGEN_ELEMENT_SYMBOLS = frozenset({"H", "D"})
PDB_MIRROR = "https://files.wwpdb.org/pub/pdb/data/structures/all/pdb/pdb"
PDB_BUNDLE_MIRROR = "ftp://ftp.wwpdb.org/pub/pdb/compatible/pdb_bundle/"
PDBE_MIRROR = "https://www.ebi.ac.uk/pdbe-srv/view/entry/"
EFETCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
# fmt: off
SEC_STRUC = ["H", "B", "E", "G", "I", "T", "S", "-"]
SEC_STRUC_DICT = {s: i for i, s in enumerate(SEC_STRUC)}
AMINO_ACID_3_TO_1 = MappingProxyType({
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
})
AMINO_ACID_1_TO_3 = MappingProxyType({one: three for three, one in AMINO_ACID_3_TO_1.items()})
STANDARD_AMINO_ACIDS = "".join(sorted(AMINO_ACID_1_TO_3))

SIDECHAIN_HBD_DICT = {
    "A": 0, "R": 3, "N": 1, "D": 0, "C": 1,
    "Q": 1, "E": 0, "G": 0, "H": 1, "I": 0,
    "L": 0, "K": 1, "M": 0, "F": 0, "P": 0,
    "S": 1, "T": 1, "W": 1, "Y": 1, "V": 0,
}

SIDECHAIN_HBA_DICT = {
    "A": 0, "R": 0, "N": 1, "D": 2, "C": 1,
    "Q": 1, "E": 2, "G": 0, "H": 1, "I": 0,
    "L": 0, "K": 0, "M": 1, "F": 0, "P": 0,
    "S": 1, "T": 1, "W": 0, "Y": 1, "V": 0,
}

HYDROPHOBICITY_DICT = {
    "A":  1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C":  2.5,
    "Q": -3.5, "E": -3.5, "G": -0.4, "H": -3.2, "I":  4.5,
    "L":  3.8, "K": -3.9, "M":  1.9, "F":  2.8, "P": -1.6,
    "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V":  4.2,
}

FORMAL_CHARGE_DICT = {
    "A":  0.0, "R":  1.0, "N":  0.0, "D": -1.0, "C":  0.0,
    "Q":  0.0, "E": -1.0, "G":  0.0, "H":  0.0, "I":  0.0,
    "L":  0.0, "K":  1.0, "M":  0.0, "F":  0.0, "P":  0.0,
    "S":  0.0, "T":  0.0, "W":  0.0, "Y":  0.0, "V":  0.0,
}

SIDECHAIN_VOLUME_DICT = {
    "A": 67.0, "R": 148.0, "N": 96.0, "D": 91.0, "C": 86.0,
    "Q": 114.0, "E": 109.0, "G": 48.0, "H": 118.0, "I": 124.0,
    "L": 124.0, "K": 135.0, "M": 124.0, "F": 135.0, "P": 90.0,
    "S": 73.0,"T": 93.0,"W": 163.0,"Y": 141.0,"V": 105.0,
}

SIDECHAIN_HEAVY_ATOM_DICT = {
    "G": 0, "A": 1, "S": 2, "C": 2, "V": 3,
    "T": 3, "P": 3, "I": 4, "L": 4, "D": 4,
    "N": 4, "M": 4, "K": 5, "E": 5, "Q": 5,
    "H": 6, "R": 7, "F": 7, "Y": 8, "W": 10,
}

SIDECHAIN_FLEXIBILITY_DICT = {
    "G": 0, "A": 0, "S": 1, "C": 1, "V": 1,
    "T": 1, "I": 2, "L": 2, "D": 2, "N": 2,
    "P": 1, "F": 2, "Y": 2, "W": 2, "H": 2,
    "M": 3, "E": 3, "Q": 3, "K": 4, "R": 4,
}

CHARGE_PH7_DICT = {
    "A": 0.0, "R": 1.0, "N": 0.0, "D": -1.0, "C": -0.05,
    "Q": 0.0, "E": -1.0, "G": 0.0, "H": 0.1, "I": 0.0,
    "L": 0.0, "K": 1.0, "M": 0.0, "F": 0.0, "P": 0.0,
    "S": 0.0, "T": 0.0, "W": 0.0, "Y": 0.0, "V": 0.0,
}

POLAR_DICT = {aa: int(aa in {"R", "N", "D", "C", "Q", "E", "H", "K", "S", "T", "Y"}) for aa in AMINO_ACID_1_TO_3}
AROMATIC_DICT = {aa: int(aa in {"F", "W", "Y", "H"}) for aa in AMINO_ACID_1_TO_3}
SULFUR_DICT = {aa: float(aa in {"C", "M"}) for aa in AMINO_ACID_1_TO_3}
BETA_BRANCHED_DICT = {aa: float(aa in {"V", "I", "T"}) for aa in AMINO_ACID_1_TO_3}
# fmt: on
