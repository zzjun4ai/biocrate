"""Type-check public imports from an installed wheel."""

from pathlib import Path

from biocrate.data import PairSplitReport, split_double_cold_three_way
from biocrate.pocket import Pocket
from biocrate.protein import ResidueNumbering, read_residue_numbering


def numbering(path: Path) -> list[ResidueNumbering]:
    return read_residue_numbering(path, max_alignments=5)


def report() -> PairSplitReport:
    _, result = split_double_cold_three_way([("a", "1"), ("b", "2"), ("c", "3")])
    return result


def pocket_model(site: Pocket) -> int:
    return Pocket.from_dict(site.to_dict()).model_id
