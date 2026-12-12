"""Rhea flat files. Each record preserves its own direction and stoichiometry."""

import csv
import gzip
import io
import re

from .._native import _C
from ..io.text import _open
from ._http import get, numeric_id

_BASE = "https://ftp.expasy.org/databases/rhea/"


def _lines(path, remote):
    if path is not None:
        with _open(path, "rt") as handle:
            yield from handle
    else:
        raw = get(_BASE + remote).content
        if remote.endswith(".gz"):
            raw = gzip.decompress(raw)
        yield from io.TextIOWrapper(io.BytesIO(raw), encoding="utf-8")


def parse_rhea_equation(equation: str) -> dict:
    """Parse a ChEBI EQUATION field, retaining symbolic coefficients and compound groups."""
    if _C is not None:
        result = _C.parse_rhea_equation(equation)
        if result is not NotImplemented:
            return result
    parts = re.split(r" (<=>|=>|=) ", equation.strip())
    if len(parts) != 3:
        raise ValueError("Expected one Rhea equation separator")

    def participants(side):
        result = []
        for token in side.split(" + "):
            match = re.fullmatch(r"(?:([1-9][0-9]*|n) )?(CHEBI:[0-9]+(?:,CHEBI:[0-9]+)*)", token)
            if not match:
                raise ValueError(f"Invalid Rhea participant: {token!r}")
            count, ids = match.groups()
            count = count or "1"
            result.append({"coefficient": int(count) if count.isdigit() else count,
                           "chebi_ids": ids.split(",")})
        return result

    return {"left": participants(parts[0]), "arrow": parts[1], "right": participants(parts[2])}


def iter_rhea_reactions(path=None):
    """Stream a local rhea-reactions.txt[.gz] or read the public compressed release once."""
    fields = {}
    for line in _lines(path, "txt/rhea-reactions.txt.gz"):
        if line.strip() == "///":
            yield {"rhea_id": fields["ENTRY"], "definition": fields["DEFINITION"],
                   "equation": fields["EQUATION"], "ec_numbers": fields.get("ENZYME", "").split()}
            fields = {}
        elif line.strip():
            key, value = line[:12].strip(), line[12:].strip()
            if key:
                fields[key] = value
            elif fields:
                fields[next(reversed(fields))] += " " + value
            else:
                raise ValueError("Unexpected Rhea continuation")
    if fields:
        raise ValueError("Truncated Rhea record")


def fetch_rhea_reaction(rhea_id) -> dict:
    target = "RHEA:" + numeric_id(rhea_id, "RHEA")
    for row in iter_rhea_reactions():
        if row["rhea_id"] == target:
            return row
    raise KeyError(target)


def fetch_rhea_participants(rhea_id) -> dict:
    return parse_rhea_equation(fetch_rhea_reaction(rhea_id)["equation"])


def iter_rhea_directions(path=None):
    """Yield master, left-to-right, right-to-left and bidirectional IDs from the official TSV."""
    rows = csv.DictReader(_lines(path, "tsv/rhea-directions.tsv"), delimiter="\t")
    for row in rows:
        yield {key: "RHEA:" + row["RHEA_ID_" + code] for key, code in
               (("master", "MASTER"), ("left_to_right", "LR"), ("right_to_left", "RL"), ("bidirectional", "BI"))}


def fetch_rhea_directions(rhea_id) -> dict:
    target = "RHEA:" + numeric_id(rhea_id, "RHEA")
    for row in iter_rhea_directions():
        if target in row.values():
            return row
    raise KeyError(target)


def iter_rhea_smiles(path=None):
    """Read the headerless rhea-reaction-smiles.tsv release, one (Rhea ID, SMILES) per row."""
    for line in _lines(path, "tsv/rhea-reaction-smiles.tsv"):
        rid, smiles = line.rstrip("\r\n").split("\t")
        yield "RHEA:" + numeric_id(rid, "RHEA"), smiles


def iter_rhea_cross_references(path):
    """Read a four-column rhea2<db>.tsv[.gz], retaining both master and directional IDs."""
    with _open(path, "rt") as handle:
        if next(handle, "").rstrip("\r\n").lstrip("\ufeff") != "RHEA_ID\tDIRECTION\tMASTER_ID\tID":
            raise ValueError("Expected RHEA_ID, DIRECTION, MASTER_ID and ID as TSV columns")
        for number, line in enumerate(handle, 2):
            if _C is not None:
                row = _C.parse_rhea_xref(line)
                if row is not NotImplemented:
                    yield row
                    continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != 4:
                raise ValueError(f"Invalid Rhea cross-reference at line {number}")
            rid, direction, master, external = fields
            if (direction not in ("UN", "LR", "RL", "BI") or not external.strip()
                    or not rid.isascii() or not rid.isdecimal() or rid.startswith("0")
                    or not master.isascii() or not master.isdecimal() or master.startswith("0")
                    or (direction == "UN") != (rid == master)):
                raise ValueError(f"Invalid Rhea cross-reference at line {number}")
            yield {"rhea_id": "RHEA:" + rid, "direction": direction,
                   "master_id": "RHEA:" + master, "external_id": external}


def iter_rhea_enzyme_reactions(uniprot_path, smiles_path):
    """Left join Rhea-UniProt rows to directed SMILES by exact Rhea ID, preserving file order."""
    structures = {}
    for rid, smiles in iter_rhea_smiles(smiles_path):
        if not smiles or (rid in structures and structures[rid] != smiles):
            raise ValueError(f"Missing or conflicting reaction SMILES for {rid}")
        structures[rid] = smiles
    for row in iter_rhea_cross_references(uniprot_path):
        row["accession"] = row.pop("external_id")
        row["smiles"] = structures.get(row["rhea_id"])
        yield row


def iter_rhea_chebi_smiles(path=None):
    """Read the two-column rhea-chebi-smiles.tsv compound export."""
    for line in _lines(path, "tsv/rhea-chebi-smiles.tsv"):
        cid, smiles = line.rstrip("\r\n").split("\t")
        yield "CHEBI:" + numeric_id(cid, "CHEBI"), smiles



def build_rhea_index(reactions_path, directions_path, *, smiles_path=None):
    """Build a local in-memory release index keyed by exact Rhea, EC and ChEBI IDs."""
    from collections import defaultdict

    reactions, direction, by_ec, by_chebi, smiles = {}, {}, defaultdict(list), defaultdict(list), {}
    for row in iter_rhea_reactions(reactions_path):
        rid = row["rhea_id"]
        if rid in reactions:
            raise ValueError(f"Duplicate Rhea reaction {rid}")
        reactions[rid] = row
        for ec in dict.fromkeys(row["ec_numbers"]):
            by_ec[ec].append(rid)
        equation = parse_rhea_equation(row["equation"])
        compounds = dict.fromkeys(cid for side in ("left", "right")
                                  for entry in equation[side] for cid in entry["chebi_ids"])
        for cid in compounds:
            by_chebi[cid].append(rid)
    for group in iter_rhea_directions(directions_path):
        for name, rid in group.items():
            if rid in direction:
                raise ValueError(f"Duplicate Rhea direction ID {rid}")
            direction[rid] = (group["master"], name)
    if smiles_path is not None:
        for rid, value in iter_rhea_smiles(smiles_path):
            if rid in smiles or not value:
                raise ValueError(f"Duplicate or empty Rhea SMILES for {rid}")
            smiles[rid] = value
    return {"reactions": reactions, "directions": direction, "smiles": smiles,
            "by_ec": dict(by_ec), "by_chebi": dict(by_chebi)}



def read_rhea_release(release, reactions_path, directions_path, *, smiles_path=None, uniprot_path=None):
    """Read local exports and record the supplied release label and actual input checksums."""
    from pathlib import Path

    from ..io import file_sha256

    if not isinstance(release, str) or not release.strip():
        raise ValueError("Expected a Rhea release label")
    paths = {"reactions": reactions_path, "directions": directions_path,
             "smiles": smiles_path, "uniprot": uniprot_path}
    files = {name: {"file": Path(path).name, "sha256": file_sha256(path)}
             for name, path in paths.items() if path is not None}
    index = build_rhea_index(reactions_path, directions_path, smiles_path=smiles_path)
    pairs = None
    if uniprot_path is not None:
        pairs = sorted({(row["external_id"], row["rhea_id"], row["master_id"], row["direction"])
                        for row in iter_rhea_cross_references(uniprot_path)})
    for name, record in files.items():
        if record["sha256"] != file_sha256(paths[name]):
            raise ValueError(f"Rhea {name} input changed during reading")
    return {"release": release, "files": files, "reactions": index["reactions"],
            "directions": index["directions"], "smiles": index["smiles"], "uniprot": pairs}


def _changes(before, after):
    shared = before.keys() & after.keys()
    return {"added": sorted(after.keys() - before.keys()),
            "removed": sorted(before.keys() - after.keys()),
            "changed": {key: {"before": before[key], "after": after[key]} for key in sorted(shared)
                        if before[key] != after[key]}}


def compare_rhea_releases(before, after):
    """Compare matched Rhea exports while preserving directed IDs and original records."""
    if before["files"].keys() != after["files"].keys():
        raise ValueError("Compare releases with the same set of Rhea export types")
    changes = {key: _changes(before[key], after[key]) for key in ("reactions", "smiles")}
    old_directions = {key: list(value) for key, value in before["directions"].items()}
    new_directions = {key: list(value) for key, value in after["directions"].items()}
    changes["directions"] = _changes(old_directions, new_directions)
    if before["uniprot"] is not None:
        old = set(map(tuple, before["uniprot"]))
        new = set(map(tuple, after["uniprot"]))

        def records(rows):
            return [{"accession": acc, "rhea_id": rid, "master_id": mid, "direction": direction}
                    for acc, rid, mid, direction in sorted(rows)]

        changes["uniprot"] = {"added": records(new - old), "removed": records(old - new)}
    return {"before": {"release": before["release"], "files": before["files"]},
            "after": {"release": after["release"], "files": after["files"]}, **changes}
