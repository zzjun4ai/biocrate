"""RDKit SDF property and structure records."""

from io import BytesIO

from .text import _atomic_path, _open


def iter_sdf(path, *, sanitize=True, remove_hs=False):
    """Yield (1-based record number, Mol or None) in original file order."""
    from rdkit import Chem

    def parse(block):
        if not block.strip():
            return None
        supplier = Chem.ForwardSDMolSupplier(BytesIO(block), sanitize=sanitize, removeHs=remove_hs)
        return next(supplier, None)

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


def write_sdf(path, molecules):
    """Write molecules and their public properties, replacing only on success."""
    from rdkit import Chem

    with _atomic_path(path) as temporary, _open(temporary, "wt") as out, Chem.SDWriter(out) as writer:
        for molecule in molecules:
            writer.write(molecule)
