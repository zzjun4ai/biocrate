from .smiles import _parse


def morgan_fingerprint(smiles: str, *, radius: int = 2, n_bits: int = 2048):
    """Return a chirality-aware RDKit ExplicitBitVect."""
    from rdkit.Chem.rdFingerprintGenerator import GetMorganGenerator

    if radius < 0 or n_bits <= 0:
        raise ValueError("Expected nonnegative radius and positive n_bits")
    generator = GetMorganGenerator(radius=radius, fpSize=n_bits, includeChirality=True)
    return generator.GetFingerprint(_parse(smiles))


def tanimoto_similarity(left: str, right: str) -> float:
    """Morgan bit fingerprint similarity for two SMILES."""
    from rdkit.DataStructs import TanimotoSimilarity

    return TanimotoSimilarity(morgan_fingerprint(left), morgan_fingerprint(right))
