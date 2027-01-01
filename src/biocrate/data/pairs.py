"""Manipulate (enzyme ID, reaction ID) records. Never infer activity from missing pairs."""

from collections import defaultdict
from collections.abc import Iterable, Mapping
from itertools import combinations
from random import Random
from typing import TypedDict

from .._native import _C
from ..enzyme import extract_reaction_ids
from .datasets import deduplicate_sequences, group_split

Pair = tuple[str, str]


class _SplitTarget(TypedDict, total=False):
    target_fraction: float


class SplitSummary(_SplitTarget):
    rows: int
    fraction: float
    components: int
    enzymes: int
    reactions: int


class SplitOverlap(TypedDict):
    left: str
    right: str
    enzymes: list[str]
    reactions: list[str]


class PairSplitReport(TypedDict):
    rows: int
    components: int
    largest_component_rows: int
    unassigned_rows: list[int]
    splits: dict[str, SplitSummary]
    overlaps: list[SplitOverlap]


def _pairs(records, enzyme_ids=None, reaction_ids=None):
    for i, pair in enumerate(records, 1):
        if not isinstance(pair, (tuple, list)) or len(pair) != 2:
            raise ValueError(f"Expected two IDs at row {i}")
        enzyme, reaction = pair
        if not isinstance(enzyme, str) or not enzyme.strip() or not isinstance(reaction, str) or not reaction.strip():
            raise ValueError(f"Expected two nonempty string IDs at row {i}")
        if enzyme_ids is not None:
            enzyme = enzyme_ids[enzyme]
            if not isinstance(enzyme, str) or not enzyme.strip():
                raise ValueError(f"Invalid mapped enzyme ID at row {i}")
        if reaction_ids is not None:
            reaction = reaction_ids[reaction]
            if not isinstance(reaction, str) or not reaction.strip():
                raise ValueError(f"Invalid mapped reaction ID at row {i}")
        yield enzyme, reaction


def build_enzyme_reaction_pairs(entries: Iterable[dict]) -> list[Pair]:
    """Unique UniProt accession and master Rhea ID pairs in first annotation order."""
    return deduplicate_pairs((entry["primaryAccession"], rid)
                             for entry in entries for rid in extract_reaction_ids(entry))


def deduplicate_pairs(pairs: Iterable[Pair], *, enzyme_ids=None, reaction_ids=None) -> list[Pair]:
    """Apply supplied original-to-representative maps before deduplication. Require complete maps."""
    return list(dict.fromkeys(_pairs(pairs, enzyme_ids, reaction_ids)))


def group_by_enzyme(pairs: Iterable[Pair]) -> dict[str, set[str]]:
    result = defaultdict(set)
    for enzyme, reaction in _pairs(pairs):
        result[enzyme].add(reaction)
    return dict(result)


def group_by_reaction(pairs: Iterable[Pair]) -> dict[str, set[str]]:
    result = defaultdict(set)
    for enzyme, reaction in _pairs(pairs):
        result[reaction].add(enzyme)
    return dict(result)


def pair_overlap(left: Iterable[Pair], right: Iterable[Pair]) -> dict:
    """Report actual shared IDs and pairs, not just their counts."""
    a, b = set(_pairs(left)), set(_pairs(right))
    return {
        "enzymes": {e for e, _ in a} & {e for e, _ in b},
        "reactions": {r for _, r in a} & {r for _, r in b},
        "pairs": a & b,
    }


def _split_records(pairs, sequences):
    representatives = None
    if sequences is not None:
        _, representatives = deduplicate_sequences(sequences.items())
    return _pairs(pairs, enzyme_ids=representatives)


def split_double_cold(pairs: Iterable[Pair], *, test_fraction: float = 0.2, seed: int = 42,
                      sequences: Mapping[str, str] | None = None):
    """Keep each connected component intact. Return original row indices, including duplicates.

    Fraction is by component count. Pass sequences to group identical enzyme sequences across IDs.
    """
    labels = _component_labels(_split_records(pairs, sequences))
    if len(set(labels)) < 2:
        raise ValueError("Need at least two connected components to isolate both enzymes and reactions")
    return group_split(map(str, labels), test_fraction=test_fraction, seed=seed)


def _component_labels(pairs):
    if _C is not None:
        return _C.component_labels(pairs)
    return _component_labels_python(pairs)


def _component_labels_python(pairs):
    first_enzyme, first_reaction = {}, {}
    parent = []

    def root(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for i, (enzyme, reaction) in enumerate(pairs):
        parent.append(i)
        a = root(first_enzyme.setdefault(enzyme, i))
        b = root(first_reaction.setdefault(reaction, i))
        # A row can join two previously separate components.
        parent[i] = min(a, b)
        parent[max(a, b)] = parent[i]
    return [root(i) for i in range(len(parent))]


def _audit_split(
    records: list[Pair], labels: list[int], splits: Mapping[str, Iterable[int]],
    desired: Mapping[str, float] | None = None,
) -> PairSplitReport:
    length = len(records)
    assignments = [None] * length
    report: dict[str, SplitSummary] = {}
    enzymes, reactions = {}, {}
    for name, indices in splits.items():
        indices = list(indices)
        enzymes[name], reactions[name] = set(), set()
        components = set()
        for i in indices:
            if type(i) is not int or not 0 <= i < length:
                raise ValueError(f"Invalid row index in {name}: {i!r}")
            if assignments[i] is not None:
                raise ValueError(f"Row {i} assigned more than once")
            assignments[i] = name
            enzyme, reaction = records[i]
            enzymes[name].add(enzyme)
            reactions[name].add(reaction)
            components.add(labels[i])
        summary: SplitSummary = {"rows": len(indices), "fraction": len(indices) / length if length else 0.0,
                   "components": len(components), "enzymes": len(enzymes[name]), "reactions": len(reactions[name])}
        if desired is not None:
            summary["target_fraction"] = desired[name]
        report[name] = summary

    component_sizes = defaultdict(int)
    for label in labels:
        component_sizes[label] += 1
    overlaps: list[SplitOverlap] = []
    for left, right in combinations(splits, 2):
        overlaps.append({"left": left, "right": right,
                         "enzymes": sorted(enzymes[left] & enzymes[right]),
                         "reactions": sorted(reactions[left] & reactions[right])})
    return {"rows": length, "components": len(component_sizes),
            "largest_component_rows": max(component_sizes.values(), default=0),
            "unassigned_rows": [i for i, name in enumerate(assignments) if name is None],
            "splits": report, "overlaps": overlaps}


def audit_pair_split(pairs: Iterable[Pair], splits: Mapping[str, Iterable[int]], *, sequences=None) -> PairSplitReport:
    """Check coverage and overlaps. With sequences, enzyme IDs are sequence representatives."""
    records = list(_split_records(pairs, sequences))
    return _audit_split(records, _component_labels(records), splits)


def split_double_cold_three_way(
    pairs: Iterable[Pair], *, validation_fraction: float = 0.1, test_fraction: float = 0.1, seed: int = 42,
    sequences: Mapping[str, str] | None = None,
) -> tuple[dict[str, list[int]], PairSplitReport]:
    """Keep components intact. With sequences, group and report enzymes by exact sequence."""
    validation_and_test = validation_fraction + test_fraction
    if not (validation_fraction > 0 and test_fraction > 0 and validation_and_test < 1):
        raise ValueError("Need positive validation and test fractions with a sum below 1")
    records = list(_split_records(pairs, sequences))
    labels = _component_labels(records)
    members = defaultdict(list)
    for i, label in enumerate(labels):
        members[label].append(i)
    if len(members) < 3:
        raise ValueError("Need at least three connected components for a three-way double-cold split")
    components = list(members.values())
    Random(seed).shuffle(components)
    components.sort(key=len, reverse=True)
    desired = {"train": 1 - validation_and_test, "validation": validation_fraction, "test": test_fraction}
    targets = {name: fraction * len(records) for name, fraction in desired.items()}
    splits: dict[str, list[int]] = {name: [] for name in desired}
    for i, rows in enumerate(components):
        empty = [name for name in splits if not splits[name]]
        candidates = empty if len(components) - i == len(empty) else splits
        # For a fixed component size, largest deficit minimizes the change in squared row error.
        name = max(candidates, key=lambda key: targets[key] - len(splits[key]))
        splits[name].extend(rows)
    for rows in splits.values():
        rows.sort()
    return splits, _audit_split(records, labels, splits, desired)
