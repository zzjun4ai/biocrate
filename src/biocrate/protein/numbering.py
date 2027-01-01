"""Author, label, observed, reference and UniProt residue numbering in mmCIF."""

from __future__ import annotations

from collections import defaultdict
from collections.abc import Mapping
from itertools import islice
from os import PathLike
import re
from typing import TypedDict

from ..io.structure import _read_cif_columns
from ..io.text import _open
from ._roles import cif_role, cif_roles
from ._cif import _ATOM_RESIDUE_FIELDS, _atom_residues, _present, _residue_key, _rows


class ResidueNumbering(TypedDict):
    model_serial: int | None
    label_asym_id: str
    label_seq_id: int | None
    residue_key: tuple[str, tuple[str, int, str]] | None
    residue_names: tuple[str, ...]
    uniprot_candidates: tuple[tuple[str, int], ...]
    observed_index: int | None
    observed: bool
    reference_index: int | None
    reference_status: str
    uniprot_status: str


def _record(serial, label, position, key):
    return {"model_serial": serial, "label_asym_id": label, "label_seq_id": position, "residue_key": key,
            "residue_names": set(), "uniprot_candidates": set(), "observed_index": None, "observed": False,
            "reference_index": None, "reference_status": "not_requested"}


def _missing_residues(cif, models, observed_labels, observed_keys):
    fields = ("PDB_model_num", "label_asym_id", "label_seq_id", "auth_asym_id", "auth_seq_id",
              "PDB_ins_code", "auth_comp_id")
    seen = set()
    for serial, label, position, author, number, insertion, name in _rows(
        cif, "_pdbx_unobs_or_zero_occ_residues", fields, optional=("PDB_ins_code",)
    ):
        serial = int(serial) if _present(serial) else None
        position = int(position) if _present(position) else None
        key = _residue_key(author, name, number, insertion)
        identity = serial, label, position
        if ((serial, key) in observed_keys and key is not None
                or position is not None and (identity in observed_labels or identity in seen)):
            continue
        if position is not None:
            seen.add(identity)
        row = _record(serial, label, position, key)
        row["residue_names"].add(name)
        yield row

    fields = ("asym_id", "seq_id", "mon_id", "pdb_strand_id", "pdb_seq_num", "pdb_ins_code")
    for label, position, name, author, number, insertion in _rows(cif, "_pdbx_poly_seq_scheme", fields):
        position = int(position)
        for serial in models:
            identity = serial, label, position
            if identity not in observed_labels and identity not in seen:
                seen.add(identity)
                row = _record(serial, label, position, _residue_key(author, name, number, insertion))
                row["residue_names"].add(name)
                yield row


def _protein_aligner():
    from Bio.Align import PairwiseAligner

    return PairwiseAligner(mode="global", match_score=1, mismatch_score=-1,
                           open_gap_score=-2, extend_gap_score=-0.5)


def _reference(sequence):
    sequence = "".join(sequence.split()).upper()
    if not re.fullmatch("[A-Z]+", sequence):
        raise ValueError("Reference sequences must contain ungapped amino acid letters")
    return sequence


def _align_observed(records, reference, aligner, limit):
    from Bio.Data.PDBData import protein_letters_3to1_extended

    letters = []
    for record in records:
        symbols = {protein_letters_3to1_extended.get(name.upper(), "X") for name in record["residue_names"]}
        letters.append(next(iter(symbols)) if len(symbols) == 1 else "X")
    possibilities = [set() for _ in records]
    alignments = iter(aligner.align(reference, "".join(letters)))
    for alignment in islice(alignments, limit):
        for ref, obs in alignment.indices.T:
            if obs >= 0:
                possibilities[int(obs)].add(int(ref) if ref >= 0 else None)
    exhausted = next(alignments, None) is None
    for record, positions in zip(records, possibilities):
        if len(positions) > 1:
            record["reference_status"] = "ambiguous_alignment"
        elif not exhausted:
            record["reference_status"] = "alignment_limit"
        elif positions == {None}:
            record["reference_status"] = "alignment_gap"
        else:
            record["reference_index"] = next(iter(positions))
            record["reference_status"] = "mapped"


def read_residue_numbering(
    path: str | PathLike[str], *, reference_sequences: Mapping[str, str] | None = None, max_alignments: int = 64,
) -> list[ResidueNumbering]:
    """Read complete residue keys and orthogonal mapping statuses from a PDBx/mmCIF file.

    Label and UniProt sequence positions are 1-based. Observed and reference
    indices are 0-based. Reference sequences are keyed by author chain ID.
    """
    if type(max_alignments) is not int or max_alignments < 1:
        raise ValueError("max_alignments must be a positive integer")
    columns = tuple(f"_atom_site.{name}" for name in _ATOM_RESIDUE_FIELDS)
    columns += ("_pdbx_unobs_or_zero_occ_residues.", "_pdbx_poly_seq_scheme.")
    columns += ("_entity.", "_entity_poly.", "_struct_asym.", "_atom_site.label_entity_id")
    with _open(path, "rt") as file:
        cif = _read_cif_columns(file, columns)
    roles = cif_roles(cif)
    observed = {}
    for (serial, label, position, key, name), candidates in _atom_residues(cif).items():
        row = observed.setdefault((serial, label, position, key), _record(serial, label, position, key))
        row["observed"] = True
        row["residue_names"].add(name)
        row["uniprot_candidates"].update(candidates)
    rows = list(observed.values())
    models = tuple(dict.fromkeys(row["model_serial"] for row in rows)) or (None,)
    known_labels = {(serial, label, pos) for serial, label, pos, _ in observed if pos is not None}
    known_keys = {(serial, key) for serial, _, _, key in observed}
    rows.extend(_missing_residues(cif, models, known_labels, known_keys))

    chains = defaultdict(list)
    for row in rows:
        key, names = row["residue_key"], row["residue_names"]
        if row["observed"] and key is not None and any(
            cif_role(roles, row["label_asym_id"], row["label_seq_id"], name, key[1][0]) == "protein"
            for name in names
        ):
            chain = row["model_serial"], row["label_asym_id"], key[0]
            row["observed_index"] = len(chains[chain])
            chains[chain].append(row)
        row["residue_names"] = tuple(sorted(names))
        candidates = tuple(sorted(row["uniprot_candidates"]))
        row["uniprot_candidates"] = candidates
        if len(candidates) == 1:
            row["uniprot_status"] = "mapped"
        elif candidates:
            row["uniprot_status"] = "ambiguous_mapping"
        else:
            row["uniprot_status"] = "missing_mapping" if row["observed"] else "missing_coordinates"

    if reference_sequences is not None:
        aligner = _protein_aligner()
        references = {chain: _reference(seq) for chain, seq in reference_sequences.items()}
        for row in rows:
            if not row["observed"]:
                row["reference_status"] = "missing_coordinates"
            else:
                row["reference_status"] = "no_reference" if row["observed_index"] is not None else "not_amino_acid"
        for (_, _, chain), records in chains.items():
            if chain in references:
                _align_observed(records, references[chain], aligner, max_alignments)
    return rows
