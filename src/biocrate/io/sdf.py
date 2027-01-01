"""RDKit SDF property and structure records."""

import json
from io import BytesIO

from .text import _atomic_path, _open


_STEREO = "BIOCRATE_STEREO_V1"


def _restore_stereo(mol):
    from rdkit import Chem

    expected, tags, original_key = json.loads(mol.GetProp(_STEREO))
    for index, tag in tags:
        mol.GetAtomWithIdx(index).SetChiralTag(Chem.ChiralType.values[tag])
    if Chem.MolToSmiles(mol) != expected:
        raise ValueError("SDF stereo annotation does not match molecule")
    if original_key and Chem.MolToInchiKey(mol) != original_key:
        if mol.GetConformer().Is3D():
            raise ValueError("SDF stereo annotation conflicts with 3D coordinates")
        mol.RemoveAllConformers()
        if Chem.MolToInchiKey(mol) != original_key:
            raise ValueError("Cannot recover original SDF InChIKey")
    mol.ClearProp(_STEREO)


def iter_sdf(path, *, sanitize=True, remove_hs=False):
    """Yield (1-based record number, Mol or None) in original file order."""
    from rdkit import Chem

    def parse(block):
        if not block.strip():
            return None
        supplier = Chem.ForwardSDMolSupplier(BytesIO(block), sanitize=sanitize, removeHs=remove_hs)
        mol = next(supplier, None)
        if mol is not None and sanitize and not remove_hs and mol.HasProp(_STEREO):
            _restore_stereo(mol)
        return mol

    with _open(path, "rb") as handle:
        record, number = bytearray(), 1
        for line in handle:
            if line.rstrip(b"\r\n \t") == b"$$$$":
                yield number, parse(record)
                number += 1
                record.clear()
            else:
                record.extend(line)
        if record.strip():
            yield number, parse(record)


def read_sdf(path):
    """Read all sanitized SDF molecules, raising at the first invalid record."""
    molecules = []
    for number, molecule in iter_sdf(path):
        if molecule is None:
            raise ValueError(f"Invalid SDF record {number}")
        molecules.append(molecule)
    return molecules


def _sdf_record(mol):
    from rdkit import Chem

    if mol.HasProp(_STEREO):
        raise ValueError(f"Reserved SDF property: {_STEREO}")
    expected = Chem.MolToSmiles(mol)

    def encode(candidate):
        text = Chem.SDWriter.GetText(candidate)
        parsed = Chem.MolFromMolBlock(text, removeHs=False)
        if parsed is None:
            raise ValueError("Cannot read back SDF molecule")
        return text, parsed

    candidate = mol
    text, parsed = encode(candidate)
    if Chem.MolToSmiles(parsed) != expected:
        # Prevent 2D coordinates from assigning unspecified double-bond geometry.
        candidate = Chem.Mol(mol)
        for bond in candidate.GetBonds():
            if bond.GetBondType() == Chem.BondType.DOUBLE and not bond.GetStereo():
                bond.SetStereo(Chem.BondStereo.STEREOANY)
        text, parsed = encode(candidate)
        if not mol.GetNumConformers() and Chem.MolToSmiles(parsed) != expected:
            from rdkit.Chem import rdCoordGen

            rdCoordGen.AddCoords(candidate)
            text, parsed = encode(candidate)

    # A generated depiction can affect InChI stereo even for identical SMILES.
    original_key = None
    if not mol.GetNumConformers() and hasattr(Chem, "MolToInchiKey"):
        key = Chem.MolToInchiKey(mol)
        if key and key != Chem.MolToInchiKey(parsed):
            original_key = key
    if not original_key and Chem.MolToSmiles(parsed) == expected:
        return text

    # Some centers (e.g. Mo) lose their tag in the mol block. Verify the
    # correction against the original isomeric SMILES before committing it.
    tags = [(a.GetIdx(), int(a.GetChiralTag())) for a, b in zip(mol.GetAtoms(), parsed.GetAtoms())
            if a.GetChiralTag() != b.GetChiralTag()]
    annotation = json.dumps([expected, tags, original_key])
    parsed.SetProp(_STEREO, annotation)
    _restore_stereo(parsed)
    candidate = Chem.Mol(candidate)
    candidate.SetProp(_STEREO, annotation)
    return Chem.SDWriter.GetText(candidate)


def write_sdf(path, molecules):
    """Write verified SDF records and public properties, replacing only on success."""
    with _atomic_path(path) as temporary, _open(temporary, "wt") as out:
        for molecule in molecules:
            out.write(_sdf_record(molecule))
