"""Coordinate-preserving cleanup and checked single-letter substitutions."""

import re

from .._native import _C
from ..core.constants import DNA_BASES, RNA_BASES
from .analysis import _ALPHABETS, normalize_sequence

# Ambiguous and extended protein letters are preserved by cleanup.
_EXTENDED_PROTEIN = _ALPHABETS["protein"] + "BJOUXZ"
_PROTEIN = frozenset(_EXTENDED_PROTEIN)
_SUBSTITUTION = re.compile(r"([A-Z])([1-9][0-9]*)([A-Z])", re.ASCII)


def clean_sequence(sequence, *, molecule_type="protein", remove_gaps=False, remove_terminal_stop=False):
    """Return the cleaned sequence and original string offsets for its retained symbols."""
    if molecule_type not in _ALPHABETS:
        raise ValueError("molecule_type must be DNA, RNA or protein")
    alphabet = _EXTENDED_PROTEIN if molecule_type == "protein" else _ALPHABETS[molecule_type]
    remove_stop = molecule_type == "protein" and remove_terminal_stop
    if _C is not None and type(sequence) is str:
        result = _C.clean_sequence_offsets(sequence, alphabet, remove_gaps, remove_stop)
        if result is not NotImplemented:
            return result
    allowed = _PROTEIN if molecule_type == "protein" else frozenset(alphabet)
    rows = [(i, ch.upper()) for i, ch in enumerate(sequence)
            if not ch.isspace() and not (remove_gaps and ch in "-.")]
    if remove_stop and rows and rows[-1][1] == "*":
        rows.pop()
    for i, ch in rows:
        if ch not in allowed:
            raise ValueError(f"Invalid {molecule_type} symbol at offset {i}: {ch!r}")
    return "".join(ch for _, ch in rows), tuple(i for i, _ in rows)


def ambiguous_positions(sequence, *, molecule_type="protein"):
    """Return zero-based positions in the cleaned sequence of unknown or ambiguous symbols."""
    seq, _ = clean_sequence(sequence, molecule_type=molecule_type)
    known = {"DNA": DNA_BASES, "RNA": RNA_BASES, "protein": _ALPHABETS["protein"] + "OU"}[molecule_type]
    return [i for i, ch in enumerate(seq) if ch not in known]


def extract_interval(sequence, start, stop, *, strand="+", rna=False):
    """Extract a zero-based half-open DNA/RNA interval on the given strand."""
    from .analysis import reverse_complement

    sequence = normalize_sequence(sequence, "RNA" if rna else "DNA")
    if strand not in ("+", "-") or not 0 <= start <= stop <= len(sequence):
        raise ValueError("Invalid interval or strand")
    fragment = sequence[start:stop]
    return reverse_complement(fragment, rna=rna) if strand == "-" and fragment else fragment


def parse_substitution(value):
    """Parse A12G as (reference, 1-based position, alternate)."""
    match = _SUBSTITUTION.fullmatch(value.strip().upper())
    if not match or match[1] not in _PROTEIN or match[3] not in _PROTEIN:
        raise ValueError(f"Invalid substitution: {value!r}")
    return match[1], int(match[2]), match[3]


def apply_substitutions(sequence, substitutions):
    """Apply checked protein substitutions. All coordinates refer to the original sequence."""
    sequence, _ = clean_sequence(sequence)
    result, seen = list(sequence), set()
    for value in substitutions:
        ref, pos, alt = parse_substitution(value)
        if pos in seen or pos > len(sequence) or sequence[pos - 1] != ref:
            raise ValueError(f"Duplicate position or reference mismatch: {value!r}")
        seen.add(pos)
        result[pos - 1] = alt
    return "".join(result)


def sequence_substitutions(reference, alternate):
    """List positional differences between two equal-length protein sequences."""
    reference, _ = clean_sequence(reference)
    alternate, _ = clean_sequence(alternate)
    if len(reference) != len(alternate):
        raise ValueError("Sequence lengths differ")
    return [f"{a}{i}{b}" for i, (a, b) in enumerate(zip(reference, alternate), 1) if a != b]
