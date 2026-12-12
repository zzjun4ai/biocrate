"""Small molecule utilities with optional RDKit support."""

from .conformation import generate_conformer
from .fingerprints import morgan_fingerprint, tanimoto_similarity
from .smiles import (
    canonicalize_smiles, fragment_smiles, iter_smiles_audit, mol_from_smiles, molecular_properties,
)

__all__ = [
    "mol_from_smiles", "canonicalize_smiles", "fragment_smiles", "iter_smiles_audit", "molecular_properties", "generate_conformer",
    "morgan_fingerprint", "tanimoto_similarity",
]
