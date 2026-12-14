"""Nucleic acid sequence utilities."""

import re
from collections import Counter

from .._native import _C
from ..core.constants import DNA_BASES
from .analysis import normalize_sequence, reverse_complement, translate_sequence

__all__ = ["reverse_complement", "translate_sequence", "transcribe", "back_transcribe",
           "six_frame_translation", "count_kmers"]

_COMPLEMENT = str.maketrans(DNA_BASES, "TGCA")
_DNA_RUN = re.compile(f"[{DNA_BASES}]+")


def transcribe(dna: str) -> str:
    """Convert coding-strand DNA to RNA in the same 5' to 3' orientation."""
    return normalize_sequence(dna, "DNA").replace("T", "U")


def back_transcribe(rna: str) -> str:
    return normalize_sequence(rna, "RNA").replace("U", "T")


def six_frame_translation(dna: str, *, table: int = 1) -> dict[int, str]:
    """Translate both strands, ignoring incomplete trailing codons in each frame."""
    dna = normalize_sequence(dna, "DNA")
    result = {}
    for sign, strand in ((1, dna), (-1, reverse_complement(dna))):
        for offset in range(3):
            end = len(strand) - (len(strand) - offset) % 3
            coding = strand[offset:end]
            result[sign * (offset + 1)] = translate_sequence(coding, table=table) if coding else ""
    return result


def count_kmers(dna: str, k: int, *, canonical: bool = False) -> dict[str, int]:
    """Count overlapping DNA words, skipping windows containing ambiguous bases.

    Canonical counts group each word with its reverse complement using the
    lexicographically smaller key. Keys are returned in sorted order.
    """
    if not isinstance(k, int) or isinstance(k, bool) or k < 1:
        raise ValueError("k must be a positive integer")
    dna = normalize_sequence(dna, "DNA")
    if k > len(dna):
        return {}
    # Avoid scanning a large, mostly empty 4**k table for a short read.
    if _C is not None and k <= 10 and 4**k <= 16 * len(dna):
        return _C.count_kmers(dna, k, canonical)
    counts = Counter()
    for run in _DNA_RUN.finditer(dna):
        for i in range(run.start(), run.end() - k + 1):
            word = dna[i:i + k]
            if canonical:
                word = min(word, word.translate(_COMPLEMENT)[::-1])
            counts[word] += 1
    return dict(sorted(counts.items()))
