"""Atom map numbers refer to participants only. Local indices are zero based."""

from .smiles import _molecules
from .standardization import _serialize


def _atoms(side):
    for i, mol in enumerate(side):
        for atom in mol.GetAtoms():
            yield (i, atom.GetIdx()), atom


def get_atom_maps(smiles: str) -> dict:
    """Return map numbers by side and (component, atom) index. Zero means unmapped."""
    left, _, right = _molecules(smiles)
    return {key: {pos: atom.GetAtomMapNum() for pos, atom in _atoms(side)}
            for key, side in (("reactants", left), ("products", right))}


def has_atom_maps(smiles: str) -> bool:
    return any(any(side.values()) for side in get_atom_maps(smiles).values())


def unmapped_atoms(smiles: str) -> dict:
    return {name: [pos for pos, idx in side.items() if not idx] for name, side in get_atom_maps(smiles).items()}


def _index(side):
    result = {}
    for pos, atom in _atoms(side):
        idx = atom.GetAtomMapNum()
        if not idx:
            raise ValueError(f"Unmapped atom at {pos}")
        if idx in result:
            raise ValueError(f"Duplicate atom map {idx}")
        result[idx] = (pos, atom)
    return result


def _mapped_sides(groups):
    a, b = _index(groups[0]), _index(groups[2])
    if a.keys() != b.keys():
        raise ValueError(f"Unpaired atom maps: {sorted(a.keys() ^ b.keys())}")
    for idx, (_, x) in a.items():
        y = b[idx][1]
        if x.GetAtomicNum() != y.GetAtomicNum() or x.GetIsotope() != y.GetIsotope():
            raise ValueError(f"Element or isotope mismatch at atom map {idx}")
    return a, b


def validate_atom_maps(smiles: str) -> None:
    """Raise ValueError for missing, duplicate, unpaired or element-inconsistent maps."""
    _mapped_sides(_molecules(smiles))


def atom_correspondence(smiles: str) -> dict:
    """Map number -> ((reactant index, atom index), (product index, atom index))."""
    a, b = _mapped_sides(_molecules(smiles))
    return {idx: (pos, b[idx][0]) for idx, (pos, _) in a.items()}


def renumber_atom_maps(smiles: str) -> str:
    """Renumber positive maps in first-seen participant order, then remaining agents."""
    groups = _molecules(smiles)
    numbers = {}
    for side in (groups[0], groups[2], groups[1]):
        for _, atom in _atoms(side):
            idx = atom.GetAtomMapNum()
            if idx:
                atom.SetAtomMapNum(numbers.setdefault(idx, len(numbers) + 1))
    return _serialize(groups)


def _bonds(side):
    for mol in side:
        for bond in mol.GetBonds():
            a, b = bond.GetBeginAtom().GetAtomMapNum(), bond.GetEndAtom().GetAtomMapNum()
            yield (min(a, b), max(a, b)), bond


def _changes(before, after, default=None):
    return {k: (before.get(k, default), after.get(k, default))
            for k in sorted(before.keys() | after.keys()) if before.get(k) != after.get(k)}


def _bond_changes(groups):
    def orders(side):
        return {key: bond.GetBondTypeAsDouble() for key, bond in _bonds(side)}

    return _changes(orders(groups[0]), orders(groups[2]), 0.0)


def bond_changes(smiles: str) -> dict:
    """Map pair -> (old, new) bond orders, with zero for absence."""
    groups = _molecules(smiles)
    _mapped_sides(groups)
    return _bond_changes(groups)
