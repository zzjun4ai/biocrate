from collections import Counter
from functools import lru_cache

from .smiles import _component_parser, _join, _molecules, split_reaction


def _serialize(groups, *, remove_maps=False, isomeric=True, sort=False):
    from rdkit import Chem

    def serialize(mol):
        if remove_maps:
            for atom in mol.GetAtoms():
                atom.SetAtomMapNum(0)
        return Chem.MolToSmiles(mol, isomericSmiles=isomeric)

    sides = [[serialize(m) for m in side] for side in groups]
    return _join(sorted(s) for s in sides) if sort else _join(sides)


def canonicalize_reaction(smiles: str, *, reverse=False, isomeric=True, include_agents=False) -> str:
    """Sort components, preserve map numbers and duplicates. Invalid inputs raise ValueError."""
    left, agents, right = _molecules(smiles)
    if reverse:
        left, right = right, left
    return _serialize((left, agents if include_agents else [], right), isomeric=isomeric, sort=True)


def remove_atom_maps(smiles: str) -> str:
    return _serialize(_molecules(smiles), remove_maps=True)


def reaction_key(smiles: str, *, ignore_direction=False, ignore_atom_maps=True,
                 include_agents=False, isomeric=True) -> str:
    """Comparison key. Keep direction, stereochemistry and repeated components by default."""
    key = _batch_reaction_key(ignore_direction=ignore_direction, ignore_atom_maps=ignore_atom_maps,
                              include_agents=include_agents, isomeric=isomeric, cached=False)
    return key(smiles)


def are_equivalent(left: str, right: str, **options) -> bool:
    return reaction_key(left, **options) == reaction_key(right, **options)


def cancel_common_components(smiles: str) -> str:
    """Cancel equal canonical components (including maps) one copy at a time."""
    left, agents, right = split_reaction(canonicalize_reaction(smiles, include_agents=True))
    a, b = Counter(left), Counter(right)
    if not a - b or not b - a:
        raise ValueError("Cancellation would leave an empty side")
    return _join(((a - b).elements(), agents, (b - a).elements()))



def _batch_reaction_key(*, ignore_direction=False, ignore_atom_maps=True,
                        include_agents=False, isomeric=True, cached=True):
    """Reuse the canonical strings of repeated components within one batch."""
    from rdkit import Chem

    parse = _component_parser()

    def canonicalize(token):
        molecule = parse(token)
        if ignore_atom_maps:
            for atom in molecule.GetAtoms():
                atom.SetAtomMapNum(0)
        return Chem.MolToSmiles(molecule, isomericSmiles=isomeric)

    if cached:
        canonicalize = lru_cache(maxsize=4096)(canonicalize)

    def key(smiles):
        left, agents, right = (sorted(map(canonicalize, side)) for side in split_reaction(smiles))
        agents = agents if include_agents else []
        forward = _join((left, agents, right))
        return min(forward, _join((right, agents, left))) if ignore_direction else forward

    return key
