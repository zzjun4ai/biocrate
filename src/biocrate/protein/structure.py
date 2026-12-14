from math import isfinite
from os import PathLike

from ..io.structure import read_structure, write_structure
from ..sequence import align_pairwise
from ._cif import WATER_RESIDUE_NAMES

DEFAULT_SOLVENT_RESIDUE_NAMES = WATER_RESIDUE_NAMES | {"GOL", "DOD", "SOL"}


def _first_model(structure):
    if isinstance(structure, (str, PathLike)):
        structure = read_structure(structure)
    if structure.level != "S":
        return structure
    model = next(iter(structure), None)
    if model is None:
        raise ValueError("Structure contains no models")
    return model


def extract_sequences(structure, *, standard: bool = False) -> dict[str, str]:
    """Return chain IDs and observed protein sequences from a file, structure or model."""
    return {
        chain.id: sequence
        for chain in _first_model(structure)
        if (sequence := chain_sequence(chain, standard=standard))
    }


def extract_sequence(structure, chain_id: str, *, standard: bool = False) -> str:
    """Extract one chain. Raise KeyError on a missing chain and ValueError for a nonprotein chain."""
    sequence = chain_sequence(_first_model(structure)[chain_id], standard=standard)
    if not sequence:
        raise ValueError(f"No observed amino acids in chain {chain_id!r}")
    return sequence


def chain_sequence(chain, *, standard: bool = False) -> str:
    """Observed amino acids in chain order. Omit waters, ligands and missing positions."""
    from Bio.Data.PDBData import protein_letters_3to1, protein_letters_3to1_extended
    from Bio.PDB.Polypeptide import is_aa

    table = protein_letters_3to1 if standard else protein_letters_3to1_extended
    return "".join(table.get(res.resname.upper(), "X") for res in chain if is_aa(res))


def map_residues(chain, reference: str) -> dict:
    """Map observed Bio.PDB residue IDs to zero-based reference indices or None.

    Uses the first optimal global alignment of standard amino acids. Check
    ambiguous alignments separately for repeated motifs or incomplete chains.
    """
    from Bio.PDB.Polypeptide import is_aa

    residues = [res.id for res in chain if is_aa(res)]
    alignment = align_pairwise(reference, chain_sequence(chain), molecule_type="protein")
    return {residues[j]: int(i) if i >= 0 else None for i, j in alignment.indices.T if j >= 0}


def ca_contacts(model, cutoff: float = 8.0) -> list:
    """Undirected C-alpha contacts in angstroms, using full residue keys."""
    from Bio.PDB import NeighborSearch
    from Bio.PDB.Polypeptide import is_aa

    if not isfinite(cutoff) or cutoff <= 0:
        raise ValueError("cutoff must be finite and positive")
    model = _first_model(model)
    atoms = [res["CA"] for res in model.get_residues() if is_aa(res) and "CA" in res]
    if len(atoms) < 2:
        return []

    def key(atom):
        residue = atom.get_parent()
        return residue.get_parent().id, residue.id

    pairs = NeighborSearch(atoms).search_all(cutoff)
    return sorted((min(key(a), key(b)), max(key(a), key(b)), float(a - b)) for a, b in pairs)


def remove_solvent(file_path, save_path, solvents=DEFAULT_SOLVENT_RESIDUE_NAMES):
    structure = read_structure(file_path)
    solvents = {x.upper() for x in solvents}
    for model in structure:  # type: ignore
        for chain in model:
            solvent_residues = [res for res in chain if res.get_resname().strip() in solvents]
            for res in solvent_residues:
                chain.detach_child(res.id)
    write_structure(save_path, structure)


def remove_hetatm(file_path, save_path):
    structure = read_structure(file_path)
    for model in structure:  # type: ignore
        for chain in model:
            hetatm_residues = [res for res in chain if res.id[0].strip() != ""]
            for res in hetatm_residues:
                chain.detach_child(res.id)
    write_structure(save_path, structure)
