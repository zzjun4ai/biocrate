"""Bioinformatics utilities grouped by domain."""

from importlib import import_module
from importlib.metadata import PackageNotFoundError, version
from typing import TYPE_CHECKING

from . import core, data, enzyme, io, molecule, pocket, protein, reaction, sequence
from ._native import HAS_C

if TYPE_CHECKING:
    from . import metrics

try:
    __version__ = version("biocrate")
except PackageNotFoundError:
    __version__ = "0.0.0"

__all__ = [
    "__version__", "HAS_C", "core", "data", "enzyme", "io", "metrics", "molecule", "pocket", "protein", "reaction", "sequence",
]


def __getattr__(name: str):
    if name == "metrics":
        return import_module(".metrics", __name__)
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
