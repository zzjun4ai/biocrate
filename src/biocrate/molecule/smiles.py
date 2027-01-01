def mol_from_smiles(smiles):
    from rdkit import Chem

    try:
        mol = _parse(smiles)
    except ValueError:
        return None
    params = Chem.RemoveHsParameters()
    params.removeDummyNeighbors = True
    return Chem.RemoveHs(mol, params)


def canonicalize_smiles(smiles: str, isomeric: bool = True):
    from rdkit import Chem

    mol = mol_from_smiles(smiles)
    if not mol:
        return None
    return Chem.MolToSmiles(mol, isomericSmiles=isomeric)


def molecular_properties(smiles: str):
    """Return (InChI, InChIKey, formula, exact mass, formal charge)."""
    from rdkit import Chem
    from rdkit.Chem import rdMolDescriptors

    try:
        mol = _parse(smiles)
    except ValueError:
        return None, None, None, None, None
    inchi = Chem.MolToInchi(mol)
    inchikey = Chem.InchiToInchiKey(inchi)  # type: ignore
    formula = rdMolDescriptors.CalcMolFormula(mol)
    weight = rdMolDescriptors.CalcExactMolWt(mol)
    charge = Chem.GetFormalCharge(mol)
    return inchi, inchikey, formula, weight, charge


def _parse(smiles: str):
    from rdkit import Chem

    smiles = smiles.strip()
    if len(smiles.splitlines()) != 1:
        raise ValueError(f"Invalid SMILES: {smiles!r}")
    params = Chem.SmilesParserParams()
    params.parseName = False
    mol = Chem.MolFromSmiles(smiles, params)
    if mol is None or not mol.GetNumAtoms():
        raise ValueError(f"Invalid SMILES: {smiles!r}")
    return mol



def fragment_smiles(smiles, *, isomeric=True):
    """List canonical SMILES for all connected components, in input order."""
    from rdkit import Chem

    return [Chem.MolToSmiles(mol, isomericSmiles=isomeric)
            for mol in Chem.GetMolFrags(_parse(smiles), asMols=True)]


def iter_smiles_audit(records):
    """Yield one result per (ID, SMILES), preserving input duplicates and failures."""
    from rdkit import Chem

    for row, (key, smiles) in enumerate(records, 1):
        record = {"row": row, "id": key, "smiles": smiles}
        try:
            mol = _parse(smiles)
        except ValueError as exc:
            yield {**record, "canonical_smiles": None, "inchi_key": None, "fragments": None, "error": str(exc)}
            continue
        yield {**record, "canonical_smiles": Chem.MolToSmiles(mol),
               "inchi_key": Chem.MolToInchiKey(mol) or None,
               "fragments": len(Chem.GetMolFrags(mol)), "error": None}
