"""Products minus reactants. Count attached H, explicit H and labelled isotopes separately."""

from collections import Counter

from .smiles import _molecules


def balance_report(smiles: str) -> dict:
    """Return None for all fields if any participant contains a wildcard."""
    left, _, right = _molecules(smiles)
    delta = Counter()
    charge = 0
    for sign, side in ((-1, left), (1, right)):
        for mol in side:
            for atom in mol.GetAtoms():
                if not atom.GetAtomicNum():
                    return {"balanced": None, "element_difference": None, "charge_difference": None}
                element = atom.GetSymbol()
                if atom.GetIsotope():
                    element = f"{atom.GetIsotope()}{element}"
                delta[element] += sign
                delta["H"] += sign * atom.GetTotalNumHs()
                charge += sign * atom.GetFormalCharge()
    diff = {k: v for k, v in sorted(delta.items()) if v}
    return {"balanced": not diff and charge == 0, "element_difference": diff, "charge_difference": charge}


def element_balance(smiles: str) -> dict | None:
    return balance_report(smiles)["element_difference"]


def charge_balance(smiles: str) -> int | None:
    return balance_report(smiles)["charge_difference"]


def is_balanced(smiles: str) -> bool | None:
    return balance_report(smiles)["balanced"]



def inspect_reaction(smiles):
    """Report syntax, RDKit validity, atom mapping and elemental/charge balance separately."""
    from .mapping import has_atom_maps, validate_atom_maps
    from .smiles import split_reaction

    report = {"syntax_valid": False, "structure_valid": False, "mapping": None, "balance": None,
              "structure_error": None, "mapping_error": None}
    try:
        split_reaction(smiles)
        report["syntax_valid"] = True
        report["balance"] = balance_report(smiles)
    except ValueError as exc:
        report["structure_error"] = str(exc)
        return report
    report["structure_valid"] = True
    report["mapping"] = "absent"
    if has_atom_maps(smiles):
        try:
            validate_atom_maps(smiles)
        except ValueError as exc:
            report.update(mapping="invalid", mapping_error=str(exc))
        else:
            report["mapping"] = "valid"
    return report
