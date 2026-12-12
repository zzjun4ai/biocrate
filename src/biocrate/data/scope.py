"""Coordinates from the SCOPe PDB snapshot."""

import re

from ..io.text import _atomic_path
from ._http import get
from .structures import _pdb_id


def download_scope(pdb_id: str, *, release: str = "2.08") -> str:
    """Download PDB coordinates from the specified SCOPe snapshot."""
    pdb_id = _pdb_id(pdb_id)
    if not re.fullmatch(r"\d+\.\d+(?:-\d{4}-\d{2}-\d{2})?", release, re.ASCII):
        raise ValueError("Expected a SCOPe release such as 2.08")
    url = f"https://scop.berkeley.edu/api/v1/releases/{release}/pdb/{pdb_id}/coordinates"
    coordinates = get(url).content
    if not any(line.startswith((b"ATOM  ", b"HETATM")) for line in coordinates.splitlines()):
        raise ValueError("SCOPe did not return PDB coordinates")
    filename = pdb_id + ".pdb"
    with _atomic_path(filename) as temporary:
        temporary.write_bytes(coordinates)
    return filename
