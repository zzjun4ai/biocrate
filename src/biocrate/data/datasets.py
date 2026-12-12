"""Prepare sequence datasets without losing IDs or splitting related groups."""

from collections.abc import Iterable
from random import Random

__all__ = ["deduplicate_sequences", "deduplicate_reactions", "group_split", "iter_reaction_audit"]


def deduplicate_sequences(records: Iterable[tuple[str, str]]) -> tuple[dict[str, str], dict[str, str]]:
    """Return first-ID FASTA records and an original-to-representative ID map.

    Match exact sequences after removing whitespace and folding case. No
    alphabet inference, reverse-complement merging or homology clustering.
    """
    representatives, mapping, seen = {}, {}, {}
    for name, sequence in records:
        if name in mapping:
            raise ValueError(f"Duplicate sequence ID: {name}")
        sequence = "".join(sequence.split()).upper()
        if not sequence:
            raise ValueError(f"Empty sequence: {name}")
        if sequence not in seen:
            seen[sequence] = name
            representatives[name] = sequence
        mapping[name] = seen[sequence]
    return representatives, mapping


def group_split(groups: Iterable[str], *, test_fraction: float = 0.2, seed: int = 42) -> tuple[list[int], list[int]]:
    """Split by group count, returning original row indices in train and test.

    Use cluster IDs to keep homologs together. The fraction is rounded to the
    nearest whole group, keeping at least one group on each side.
    """
    if not 0 < test_fraction < 1:
        raise ValueError("test_fraction must be between zero and one")
    labels = list(groups)
    if any(not isinstance(group, str) or not group.strip() for group in labels):
        raise ValueError("Expected nonempty group IDs")
    unique = list(dict.fromkeys(labels))
    if len(unique) < 2:
        raise ValueError("At least two groups are required")
    count = min(len(unique) - 1, max(1, round(len(unique) * test_fraction)))
    selected = set(Random(seed).sample(unique, count))
    train, test = [], []
    for i, label in enumerate(labels):
        (test if label in selected else train).append(i)
    return train, test


def deduplicate_reactions(records: Iterable[tuple[str, str]], **options) -> tuple[dict[str, str], dict[str, str]]:
    """Keep the first unmodified SMILES per reaction key and map input IDs to representative IDs."""
    from ..reaction.standardization import _batch_reaction_key

    reaction_key = _batch_reaction_key(**options)

    representatives, mapping, seen = {}, {}, {}
    for name, smiles in records:
        if name in mapping:
            raise ValueError(f"Duplicate reaction ID: {name}")
        try:
            key = reaction_key(smiles)
        except ValueError as exc:
            raise ValueError(f"Invalid reaction {name!r}: {exc}") from exc
        if key not in seen:
            representatives[name] = smiles
            seen[key] = name
        mapping[name] = seen[key]
    return representatives, mapping


def iter_reaction_audit(records: Iterable[tuple[str, str]], **options):
    """Emit one result per row, including malformed SMILES and duplicate IDs. Row numbers start at 1."""
    from ..reaction.standardization import _batch_reaction_key

    reaction_key = _batch_reaction_key(**options)

    ids, first = set(), {}
    for number, (name, smiles) in enumerate(records, 1):
        result = {"row": number, "id": name, "smiles": smiles, "key": None, "representative": None}
        if not isinstance(name, str) or not name.strip():
            yield {**result, "status": "invalid_id", "error": "Expected a nonempty string ID"}
            continue
        if name in ids:
            yield {**result, "status": "duplicate_id", "error": "Repeated ID"}
            continue
        ids.add(name)
        try:
            key = reaction_key(smiles)
        except ValueError as exc:
            yield {**result, "status": "invalid_reaction", "error": str(exc)}
            continue
        representative = first.setdefault(key, name)
        yield {**result, "key": key, "representative": representative,
               "status": "ok" if representative == name else "duplicate_reaction", "error": None}



def split_groups_three_way(groups, *, validation_fraction=0.1, test_fraction=0.1, seed=42):
    """Split original row indices into train, validation and test by group count."""
    if not 0 < validation_fraction < 1 or not 0 < test_fraction < 1 or validation_fraction + test_fraction >= 1:
        raise ValueError("Need positive validation and test fractions with a sum below 1")
    groups = list(groups)
    ids = list(dict.fromkeys(groups))
    if len(ids) < 3 or any(not isinstance(key, str) or not key.strip() for key in ids):
        raise ValueError("Expected at least three nonempty group IDs")
    Random(seed).shuffle(ids)
    test_size = max(1, min(len(ids) - 2, round(len(ids) * test_fraction)))
    valid_size = max(1, min(len(ids) - test_size - 1, round(len(ids) * validation_fraction)))
    test, valid = set(ids[:test_size]), set(ids[test_size:test_size + valid_size])
    result = {"train": [], "validation": [], "test": []}
    for i, group in enumerate(groups):
        result["test" if group in test else "validation" if group in valid else "train"].append(i)
    return result
