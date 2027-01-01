def generate_conformer(smiles, num_conformers=20):
    """Generate candidate conformers and return one RDKit molecule with a single conformer."""
    from rdkit import Chem
    from rdkit.Chem import AllChem

    from .smiles import _parse

    try:
        mol = _parse(smiles)
    except ValueError:
        return None

    mol = Chem.AddHs(mol)

    ps = AllChem.ETKDGv3()  # type: ignore
    ps.randomSeed = 42
    ps.pruneRmsThresh = 0.75

    cids = AllChem.EmbedMultipleConfs(mol, numConfs=num_conformers, params=ps)  # type: ignore
    if len(cids) == 0:
        return None

    if AllChem.MMFFHasAllMoleculeParams(mol):  # type: ignore
        res = AllChem.MMFFOptimizeMoleculeConfs(mol, numThreads=16)  # type: ignore
    else:
        res = AllChem.UFFOptimizeMoleculeConfs(mol, numThreads=16)  # type: ignore

    best_idx, _ = min(enumerate(res), key=lambda item: item[1][1] if item[1][0] == 0 else float("inf"))
    best_conf_id = cids[best_idx]

    conf = Chem.Conformer(mol.GetConformer(best_conf_id))

    new_mol = Chem.Mol(mol)
    new_mol.RemoveAllConformers()
    new_mol.AddConformer(conf, assignId=True)

    return Chem.RemoveHs(new_mol)
