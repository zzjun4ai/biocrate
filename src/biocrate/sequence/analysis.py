"""Validated sequence helpers backed by Biopython."""

from collections import Counter
from math import isfinite

from .._native import _C
from ..core.constants import DNA_IUPAC_ALPHABET, RNA_IUPAC_ALPHABET, STANDARD_AMINO_ACIDS

__all__ = [
    "normalize_sequence", "sequence_stats", "reverse_complement", "translate_sequence",
    "protein_properties", "align_pairwise",
]

_ALPHABETS = {
    "DNA": DNA_IUPAC_ALPHABET,
    "RNA": RNA_IUPAC_ALPHABET,
    "protein": STANDARD_AMINO_ACIDS,
}


def normalize_sequence(sequence: str, molecule_type: str = "DNA") -> str:
    """Remove whitespace, uppercase and validate the DNA, RNA or standard protein alphabet."""
    if not isinstance(sequence, str):
        raise TypeError("sequence must be a string")
    if molecule_type not in _ALPHABETS:
        raise ValueError("molecule_type must be DNA, RNA or protein")
    if _C is not None:
        result = _C.normalize_sequence(sequence, _ALPHABETS[molecule_type])
        if result is not NotImplemented:
            return result
    sequence = "".join(sequence.split()).upper()
    if not sequence:
        raise ValueError("sequence must not be empty")
    invalid = set(sequence) - set(_ALPHABETS[molecule_type])
    if invalid:
        raise ValueError(f"Invalid {molecule_type} symbols: {''.join(sorted(invalid))}")
    return sequence


def sequence_stats(sequence: str, *, molecule_type: str = "DNA") -> dict:
    """Return length and counts; nucleotide GC uses weighted IUPAC ambiguity (0–1)."""
    sequence = normalize_sequence(sequence, molecule_type)
    counts = dict(Counter(sequence)) if _C is None else _C.ascii_counts(sequence)
    result = {"length": len(sequence), "counts": counts}
    if molecule_type != "protein":
        weights = (2/3, 1/3, 1/3, 1/2, 1/2, 1/2, 1/2, 2/3, 1/2, 1/2)
        gc = sum(counts.get(base, 0) for base in "CGS")
        gc += sum(counts.get(base, 0) * weight for base, weight in zip("BDHKMNRVXY", weights))
        result["gc_fraction"] = gc / len(sequence)
    return result


def reverse_complement(sequence: str, *, rna: bool = False) -> str:
    """Reverse complement DNA or RNA, including IUPAC ambiguity symbols."""
    from Bio.Seq import Seq

    seq = Seq(normalize_sequence(sequence, "RNA" if rna else "DNA"))
    return str(seq.reverse_complement_rna() if rna else seq.reverse_complement())


def translate_sequence(sequence: str, *, rna: bool = False, table: int = 1,
                       to_stop: bool = False, cds: bool = False) -> str:
    """Translate complete codons; ambiguous codons may yield X, stops yield *.

    table is an NCBI genetic-code ID. cds=True validates a complete coding
    sequence (start, terminal stop and no internal stop) through Biopython.
    """
    from Bio.Seq import Seq

    sequence = normalize_sequence(sequence, "RNA" if rna else "DNA")
    if len(sequence) % 3:
        raise ValueError("sequence length must be a multiple of three")
    return str(Seq(sequence).translate(table=table, to_stop=to_stop, cds=cds))


def protein_properties(sequence: str) -> dict[str, float]:
    """Compute properties of an unmodified peptide of the 20 standard amino acids.

    Molecular weight is in Da (average masses); other values are dimensionless.
    """
    from Bio.SeqUtils.ProtParam import ProteinAnalysis

    analysis = ProteinAnalysis(normalize_sequence(sequence, "protein"))
    return {
        "molecular_weight": analysis.molecular_weight(),
        "isoelectric_point": analysis.isoelectric_point(),
        "aromaticity": analysis.aromaticity(),
        "gravy": analysis.gravy(),
    }


def align_pairwise(target: str, query: str, *, molecule_type: str = "DNA",
                   mode: str = "global", match_score: float = 1.0,
                   mismatch_score: float = -1.0, open_gap_score: float = -2.0,
                   extend_gap_score: float = -0.5):
    """Return the first best Bio.Align.Alignment, or None for no local match.

    Inputs are ungapped; ambiguity symbols match literally. Scores use simple
    match/mismatch scoring, including for proteins. Coordinates are zero-based,
    half-open; local alignments omit unaligned ends. Intended for short pairs,
    not genome-scale search. Equal-scoring alternatives are not enumerated.
    """
    from Bio.Align import PairwiseAligner

    target = normalize_sequence(target, molecule_type)
    query = normalize_sequence(query, molecule_type)
    if mode not in {"global", "local"}:
        raise ValueError("mode must be global or local")
    if not all(isfinite(score) for score in (match_score, mismatch_score, open_gap_score, extend_gap_score)):
        raise ValueError("alignment scores must be finite")
    aligner = PairwiseAligner(mode=mode, match_score=match_score,
                              mismatch_score=mismatch_score, open_gap_score=open_gap_score,
                              extend_gap_score=extend_gap_score)
    return next(iter(aligner.align(target, query)), None)
