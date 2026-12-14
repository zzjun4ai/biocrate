"""Reaction SMILES syntax and chemical validation."""

from .._native import _C

REACTION_SIDE_SEPARATOR = ">"
COMPONENT_SEPARATOR = "."


def split_reaction(smiles: str) -> tuple[list[str], list[str], list[str]]:
    """Split reactants, agents and products, retaining duplicates and order."""
    if _C is not None:
        result = _C.split_reaction(smiles)
        if result is not NotImplemented:
            return result
    if not isinstance(smiles, str) or smiles.count(REACTION_SIDE_SEPARATOR) != 2:
        raise ValueError("Expected reactants>agents>products or reactants>>products")
    text = smiles.strip()
    left, middle, right = text.split(REACTION_SIDE_SEPARATOR)
    groups = (left.split(COMPONENT_SEPARATOR), middle.split(COMPONENT_SEPARATOR) if middle else [],
              right.split(COMPONENT_SEPARATOR))
    if len(text.split()) != 1 or "" in groups[0] or "" in groups[1] or "" in groups[2]:
        raise ValueError("Empty component or whitespace inside reaction SMILES")
    return groups


def _component_parser():
    from rdkit import Chem

    params = Chem.SmilesParserParams()
    params.parseName = False
    params.removeHs = False  # Explicit mapped H must survive correspondence checks.

    def parse(token):
        mol = Chem.MolFromSmiles(token, params)
        if mol is None or not mol.GetNumAtoms():
            raise ValueError(f"Invalid reaction component: {token!r}")
        return mol

    return parse


def _molecules(smiles):
    parse = _component_parser()
    return tuple([parse(token) for token in group] for group in split_reaction(smiles))


def _join(groups):
    return REACTION_SIDE_SEPARATOR.join(COMPONENT_SEPARATOR.join(side) for side in groups)


def is_valid_reaction(smiles: str) -> bool:
    """Check syntax and RDKit parsing, independent of balance and mapping."""
    try:
        _molecules(smiles)
    except ValueError:
        return False
    return True


def get_reactants(smiles: str) -> list[str]:
    return split_reaction(smiles)[0]


def get_agents(smiles: str) -> list[str]:
    return split_reaction(smiles)[1]


def get_products(smiles: str) -> list[str]:
    return split_reaction(smiles)[2]


def reverse_reaction(smiles: str) -> str:
    left, agents, right = split_reaction(smiles)
    return _join((right, agents, left))


def remove_agents(smiles: str) -> str:
    left, _, right = split_reaction(smiles)
    return _join((left, [], right))


def largest_reactant(smiles: str) -> str:
    """Largest heavy-atom count, first in input order on ties."""
    left = _molecules(smiles)[0]
    return get_reactants(smiles)[max(range(len(left)), key=lambda i: left[i].GetNumHeavyAtoms())]



def replace_reaction_components(smiles, *, reactants=None, agents=None, products=None):
    """Replace specified sides with ordered components and validate the result."""
    groups = split_reaction(smiles)
    updated = _join(original if new is None else new
                    for original, new in zip(groups, (reactants, agents, products)))
    _molecules(updated)
    return updated
