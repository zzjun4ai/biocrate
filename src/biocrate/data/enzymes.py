"""Catalytic residue, domain, pathway and kinetic records."""

import csv
import json
import re

from ..io.text import _open
from ._http import get


def fetch_catalytic_residues(accession: str) -> list[dict]:
    """Curated M-CSA residue records containing the requested UniProt accession."""
    accession = accession.strip().upper()
    records = get("https://www.ebi.ac.uk/thornton-srv/m-csa/api/residues/",
                  **{"format": "json", "entries.proteins.sequences.uniprot_ids": accession}).json()
    return [r for r in records if any(s["uniprot_id"] == accession for s in r["residue_sequences"])]


def fetch_interpro_entries(accession: str) -> list[dict]:
    url = f"https://www.ebi.ac.uk/interpro/api/entry/interpro/protein/uniprot/{accession.upper()}/"
    entries = []
    while url:
        response = get(url)
        if response.status_code == 204:
            break
        page = response.json()
        entries.extend(page["results"])
        url = page["next"]
    return entries


def fetch_kegg_reaction(reaction_id: str) -> str:
    """Return one raw KEGG REACTION flat-file entry."""
    if not re.fullmatch("R[0-9]{5}", reaction_id):
        raise ValueError("Expected KEGG reaction ID Rxxxxx")
    return get("https://rest.kegg.jp/get/rn:" + reaction_id).text


def read_brenda_enzymes(path) -> dict:
    """Read the enzyme dictionary from a BRENDA JSON export (.json or .json.gz)."""
    with _open(path, "rt") as handle:
        return json.load(handle)["data"]


def iter_sabio_kinetics(path):
    """Stream SABIO-RK exported TSV records, retaining units and conditions as strings."""
    with _open(path, "rt") as handle:
        rows = csv.DictReader(handle, delimiter="\t")
        if not rows.fieldnames or len(rows.fieldnames) < 2:
            raise ValueError("Expected a TSV export with column names")
        yield from rows
