"""Reaction SMARTS are queries. Keep their atom and bond constraints intact."""

from .center import _environment
from .smiles import COMPONENT_SEPARATOR, REACTION_SIDE_SEPARATOR, _molecules


def parse_reaction_template(smarts: str):
    """Parse an RDKit ChemicalReaction without applying molecule sanitization to queries."""
    from rdkit.Chem.rdChemReactions import ReactionFromSmarts

    if not isinstance(smarts, str) or smarts.count(REACTION_SIDE_SEPARATOR) != 2:
        raise ValueError("Expected reaction SMARTS")
    template = ReactionFromSmarts(smarts)
    if template is None or not template.GetNumReactantTemplates() or not template.GetNumProductTemplates():
        raise ValueError("Template needs reactants and products")
    return template


def extract_reaction_template(smiles: str, radius: int = 1) -> str:
    """Local mapped fragment SMARTS. Keep the same map set on each side."""
    from rdkit import Chem
    from rdkit.Chem import rdqueries

    groups = _molecules(smiles)
    ids = _environment(groups, radius)
    if not ids:
        raise ValueError("No mapped changes")

    def fragments(side):
        result = []
        for mol in side:
            indices = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomMapNum() in ids]
            if indices:
                for idx in indices:
                    atom = mol.GetAtomWithIdx(idx)
                    if atom.GetAtomicNum() != 1:
                        # Plain MolFragmentToSmarts can discard hydrogen-only changes.
                        count = atom.GetTotalNumHs(includeNeighbors=True)
                        query = rdqueries.ReplaceAtomWithQueryAtom(mol, atom)
                        query.ExpandQuery(rdqueries.HCountEqualsQueryAtom(count))
                result.append(Chem.MolFragmentToSmarts(mol, indices, isomericSmarts=True))
        return COMPONENT_SEPARATOR.join(result)

    return fragments(groups[0]) + ">>" + fragments(groups[2])
