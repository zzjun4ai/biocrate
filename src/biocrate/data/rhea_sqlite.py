"""Indexed, read-only queries against a local Rhea release snapshot."""

import json
import sqlite3
from contextlib import closing
from pathlib import Path

from ..io.text import _atomic_path
from ._http import numeric_id
from .rhea import parse_rhea_equation

_SCHEMA = """
PRAGMA user_version = 1;
CREATE TABLE metadata (document TEXT NOT NULL);
CREATE TABLE reaction (
    rhea_id TEXT PRIMARY KEY,
    master_id TEXT,
    direction TEXT,
    smiles TEXT,
    document TEXT
) WITHOUT ROWID;
CREATE TABLE ec (
    value TEXT,
    rhea_id TEXT,
    PRIMARY KEY (value, rhea_id)
) WITHOUT ROWID;
CREATE TABLE chebi (
    value TEXT,
    rhea_id TEXT,
    PRIMARY KEY (value, rhea_id)
) WITHOUT ROWID;
CREATE TABLE uniprot (
    accession TEXT,
    rhea_id TEXT,
    master_id TEXT,
    direction TEXT,
    PRIMARY KEY (accession, rhea_id, master_id, direction)
) WITHOUT ROWID;
"""


def _participants(reactions):
    for rid, reaction in reactions.items():
        equation = parse_rhea_equation(reaction["equation"])
        compounds = {compound for side in ("left", "right") for row in equation[side]
                     for compound in row["chebi_ids"]}
        for compound in sorted(compounds):
            yield compound, rid


def write_rhea_database(path, snapshot):
    """Atomically save the result of read_rhea_release as an SQLite database."""
    records, directions, smiles = (snapshot[key] for key in ("reactions", "directions", "smiles"))
    associations = snapshot["uniprot"] or ()
    ids = records.keys() | directions.keys() | smiles.keys() | {row[1] for row in associations}
    with _atomic_path(path) as temporary:
        with closing(sqlite3.connect(temporary)) as connection:
            connection.executescript(_SCHEMA)
            with connection:
                metadata = {key: snapshot[key] for key in ("release", "files")}
                connection.execute("INSERT INTO metadata VALUES (?)", (json.dumps(metadata),))
                connection.executemany(
                    "INSERT INTO reaction VALUES (?, ?, ?, ?, ?)",
                    ((rid, *directions.get(rid, (None, None)), smiles.get(rid),
                      json.dumps(records[rid]) if rid in records else None) for rid in sorted(ids)),
                )
                connection.executemany("INSERT INTO ec VALUES (?, ?)",
                                       ((ec, rid) for rid, reaction in records.items()
                                        for ec in dict.fromkeys(reaction["ec_numbers"])))
                connection.executemany("INSERT INTO chebi VALUES (?, ?)", _participants(records))
                connection.executemany("INSERT INTO uniprot VALUES (?, ?, ?, ?)",
                                       sorted({tuple(row) for row in associations}))


def _open_database(path):
    connection = sqlite3.connect(Path(path).resolve().as_uri() + "?mode=ro", uri=True)
    try:
        if connection.execute("PRAGMA user_version").fetchone() != (1,):
            raise ValueError("Unsupported Rhea database version")
    except BaseException:
        connection.close()
        raise
    return connection


def read_rhea_database_metadata(path):
    """Read release label and export file checksums from a saved database."""
    with closing(_open_database(path)) as connection:
        return json.loads(connection.execute("SELECT document FROM metadata").fetchone()[0])


def query_rhea_database(path, *, rhea_id=None, ec_number=None, chebi_id=None, accession=None):
    """Stream exact matching Rhea records and preserve directional IDs.

    Supplied filters are combined with AND. Entries found only in directional
    or external tables have a None reaction document.
    """
    # Joined posting lists let SQLite start from a selective index without scanning reactions.
    joins, conditions, parameters = [], [], []
    if rhea_id is not None:
        conditions.append("r.rhea_id = ?")
        parameters.append("RHEA:" + numeric_id(rhea_id, "RHEA"))
    for table, field, value in (("ec", "value", ec_number), ("chebi", "value", chebi_id),
                                ("uniprot", "accession", accession)):
        if value is not None:
            if table == "chebi":
                value = "CHEBI:" + numeric_id(value, "CHEBI")
            elif table == "uniprot":
                value = value.strip().upper()
            joins.append(f"JOIN {table} ON {table}.rhea_id = r.rhea_id")
            conditions.append(f"{table}.{field} = ?")
            parameters.append(value)
    if not conditions:
        raise ValueError("Expected at least one Rhea query filter")
    query = "SELECT DISTINCT r.* FROM reaction AS r " + " ".join(joins)
    query += " WHERE " + " AND ".join(conditions) + " ORDER BY r.rhea_id"
    with closing(_open_database(path)) as connection:
        for rid, master, direction, smiles, record in connection.execute(query, parameters):
            yield {"rhea_id": rid, "master_id": master, "direction": direction, "smiles": smiles,
                   "reaction": json.loads(record) if record is not None else None}
