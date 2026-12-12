"""Mapped changes and neighborhoods in the union of reactant and product graphs."""

from .mapping import _bond_changes, _bonds, _changes, _mapped_sides
from .smiles import _molecules


def _atom_changes(sides):
    def compare(prop):
        return _changes(*({k: prop(atom) for k, (_, atom) in side.items()} for side in sides))

    return {
        "charge_changes": compare(lambda a: a.GetFormalCharge()),
        "hydrogen_changes": compare(lambda a: a.GetTotalNumHs(includeNeighbors=True)),
        "radical_changes": compare(lambda a: a.GetNumRadicalElectrons()),
    }


def atom_changes(smiles: str) -> dict:
    return _atom_changes(_mapped_sides(_molecules(smiles)))


def _tetrahedral(side):
    from rdkit.Chem import ChiralType

    tags = {ChiralType.CHI_TETRAHEDRAL_CW: 1, ChiralType.CHI_TETRAHEDRAL_CCW: -1}
    result = {}
    for idx, (_, atom) in side.items():
        sign = tags.get(atom.GetChiralTag())
        if sign:
            # Normalize RDKit's local winding to ascending map order (implicit H last).
            ids = [n.GetAtomMapNum() for n in atom.GetNeighbors()]
            inversions = sum(a > b for i, a in enumerate(ids) for b in ids[i + 1:])
            result[idx] = -sign if inversions % 2 else sign
    return result


def _double_bonds(side):
    from rdkit.Chem import BondStereo

    tags = {BondStereo.STEREOZ: 1, BondStereo.STEREOCIS: 1,
            BondStereo.STEREOE: -1, BondStereo.STEREOTRANS: -1}
    result = {}
    for key, bond in _bonds(side):
        sign = tags.get(bond.GetStereo())
        if sign:
            # Use the lowest mapped neighbor as reference at each end.
            for end, ref in zip((bond.GetBeginAtom(), bond.GetEndAtom()), bond.GetStereoAtoms()):
                chosen = end.GetOwningMol().GetAtomWithIdx(ref).GetAtomMapNum()
                if chosen != min(n.GetAtomMapNum() for n in end.GetNeighbors() if n.GetAtomMapNum() not in key):
                    sign = -sign
            result[key] = sign
    return result


def _stereo_changes(groups, sides):
    return {
        "tetrahedral_changes": _changes(*map(_tetrahedral, sides)),
        "double_bond_changes": _changes(_double_bonds(groups[0]), _double_bonds(groups[2])),
    }


def stereochemical_changes(smiles: str) -> dict:
    """Relative map-order signs, not CIP descriptors. None denotes unspecified/absent stereo."""
    groups = _molecules(smiles)
    return _stereo_changes(groups, _mapped_sides(groups))


def _center(groups):
    sides = _mapped_sides(groups)
    bonds = _bond_changes(groups)
    atoms = _atom_changes(sides)
    stereo = _stereo_changes(groups, sides)
    ids = set(stereo["tetrahedral_changes"]).union(*atoms.values())
    for pair in bonds.keys() | stereo["double_bond_changes"].keys():
        ids.update(pair)
    return {
        "atom_maps": sorted(ids),
        "formed_bonds": [k for k, (a, b) in bonds.items() if not a],
        "broken_bonds": [k for k, (a, b) in bonds.items() if not b],
        "changed_bonds": {k: v for k, v in bonds.items() if all(v)},
        **atoms, **stereo,
    }


def reaction_center(smiles: str) -> dict:
    """Changes in a fully mapped reaction, keyed by positive atom-map numbers."""
    return _center(_molecules(smiles))


def _environment(groups, radius):
    if type(radius) is not int or radius < 0:
        raise ValueError("radius must be a nonnegative integer")
    ids = set(_center(groups)["atom_maps"])
    edges = [pair for side in (groups[0], groups[2]) for pair, _ in _bonds(side)]
    for _ in range(radius):
        extra = {x for pair in edges if ids.intersection(pair) for x in pair} - ids
        if not extra:
            break
        ids.update(extra)
    return ids


def center_environment(smiles: str, radius: int = 1) -> list[int]:
    return sorted(_environment(_molecules(smiles), radius))
