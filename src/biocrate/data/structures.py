"""RCSB, AlphaFold DB and residue-level PDBe SIFTS mappings."""

import io
import re
from pathlib import Path

from ..io.text import _open
from ._http import get

RCSB_DOWNLOAD_URL = "https://files.rcsb.org/download/"
RCSB_FASTA_URL = "https://www.rcsb.org/fasta/entry/"
RCSB_LIGAND_URL = "https://data.rcsb.org/rest/v1/core/chemcomp/"


def _pdb_id(value):
    if not re.fullmatch("[a-zA-Z0-9]{4}", value):
        raise ValueError("Expected a four-character PDB code")
    return value.lower()


def download_rcsb_cif(pdb_id: str) -> str:
    name = _pdb_id(pdb_id) + ".cif"
    Path(name).write_bytes(get(RCSB_DOWNLOAD_URL + name).content)
    return name


def download_rcsb_pdb(pdb_id: str) -> str:
    name = _pdb_id(pdb_id) + ".pdb"
    Path(name).write_bytes(get(RCSB_DOWNLOAD_URL + name).content)
    return name


def fetch_rcsb_ligand_info(ligand_id: str) -> dict:
    return get(RCSB_LIGAND_URL + ligand_id.upper()).json()


def fetch_rcsb_fasta(pdb_id: str) -> str:
    return get(RCSB_FASTA_URL + _pdb_id(pdb_id).upper()).text


def fetch_rcsb_chain_fasta(pdb_id: str, chain_id: str) -> str:
    """Return the complete entity FASTA record for an author chain ID."""
    for record in fetch_rcsb_fasta(pdb_id).split(">")[1:]:
        field = record.splitlines()[0].split("|")[1]
        for chain in re.sub(r"^Chains? ", "", field).split(","):
            match = re.search(r"\[auth ([^\]]+)\]", chain)
            if chain_id == (match[1] if match else chain.strip()):
                return ">" + record
    raise KeyError(chain_id)


def fetch_alphafold_predictions(accession: str) -> list[dict]:
    """Return available prediction metadata including versioned coordinate URLs."""
    return get(f"https://alphafold.ebi.ac.uk/api/prediction/{accession.upper()}").json()


def _sifts(handle):
    from ..io.structure import _read_cif_columns
    columns = ("pdbx_PDB_model_num", "auth_asym_id", "auth_seq_id", "pdbx_PDB_ins_code",
               "pdbx_sifts_xref_db_acc", "pdbx_sifts_xref_db_num")
    keys = tuple("_atom_site." + name for name in columns)
    cif = _read_cif_columns(handle, keys)
    result = {}
    for model, chain, seq, ins, acc, pos in zip(*(cif[key] for key in keys), strict=True):
        if acc in (".", "?") or pos in (".", "?"):
            continue
        key = (int(model), chain, int(seq), "" if ins in (".", "?") else ins)
        result[key] = (acc, int(pos))
    return result


def read_residue_mapping(path) -> dict:
    """Read observed residue mappings from a PDBe updated mmCIF, optionally gzip compressed."""
    with _open(path, "rt") as handle:
        return _sifts(handle)


def fetch_residue_mapping(pdb_id: str) -> dict:
    url = f"https://www.ebi.ac.uk/pdbe/entry-files/download/{_pdb_id(pdb_id)}_updated.cif"
    return _sifts(io.StringIO(get(url).text))
