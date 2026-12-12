"""A portable selection within a single structure model."""

from __future__ import annotations

from collections.abc import Iterator, Mapping
from dataclasses import asdict, dataclass
from math import isfinite
from os import PathLike
from re import fullmatch
from typing import Any, TypeAlias

from ..io.structure import read_structure

ResidueKey: TypeAlias = tuple[str, tuple[str, int, str]]


def _key(value):
    chain, (flag, number, code) = value
    if (not all(isinstance(s, str) and s for s in (chain, flag, code))
            or type(number) is not int):
        raise ValueError(f"Invalid residue key: {value!r}")
    return chain, (flag, number, code)


def _point(center):
    xyz = tuple(map(float, center))
    if len(xyz) != 3 or not all(map(isfinite, xyz)):
        raise ValueError("Expected three finite coordinates")
    return xyz


def _radius(radius):
    if not isfinite(radius) or radius <= 0:
        raise ValueError("Radius must be finite and positive")
    return float(radius)


@dataclass(frozen=True, slots=True)
class Pocket:
    """Residues in author numbering. Does not hold a reference to the structure."""

    residue_ids: tuple[ResidueKey, ...]
    structure_id: str
    model_id: int = 0
    pocket_id: str | None = None
    ligand_id: ResidueKey | None = None
    center: tuple[float, float, float] | None = None
    radius: float | None = None
    source: str | None = None
    score: float | None = None
    source_sha256: str | None = None
    assembly_id: str | None = None
    altloc_policy: str = "biopython_selected"
    contact_distances: tuple[tuple[ResidueKey, float], ...] = ()
    residue_frame: str | None = None

    def __post_init__(self):
        if not isinstance(self.structure_id, str) or not self.structure_id.strip() or type(self.model_id) is not int:
            raise ValueError("Expected a structure ID and integer model ID")
        ids = tuple(dict.fromkeys(map(_key, self.residue_ids)))
        object.__setattr__(self, "residue_ids", ids)
        if self.ligand_id is not None:
            object.__setattr__(self, "ligand_id", _key(self.ligand_id))
        if self.center is not None:
            object.__setattr__(self, "center", _point(self.center))
        if self.radius is not None:
            object.__setattr__(self, "radius", _radius(self.radius))
        if any(value is not None and not isinstance(value, str) for value in (self.pocket_id, self.source)):
            raise ValueError("Pocket ID and source must be strings")
        if self.source_sha256 is not None and not fullmatch(r"[0-9a-f]{64}", self.source_sha256):
            raise ValueError("Expected a lowercase SHA-256 checksum")
        if self.assembly_id is not None and not isinstance(self.assembly_id, str):
            raise ValueError("Expected a string assembly ID")
        if self.altloc_policy != "biopython_selected":
            raise ValueError("Unsupported alternate-conformer policy")
        keys = set(ids)
        distances = {}
        for key, distance in self.contact_distances:
            key, distance = _key(key), float(distance)
            if key not in keys:
                continue
            if key in distances or not isfinite(distance) or distance < 0:
                raise ValueError("Expected one finite nonnegative contact distance per residue")
            distances[key] = distance
        object.__setattr__(self, "contact_distances", tuple(distances.items()))
        if self.score is not None:
            if not isfinite(self.score):
                raise ValueError("Expected a finite score")
            object.__setattr__(self, "score", float(self.score))

    def __len__(self) -> int:
        return len(self.residue_ids)

    def __iter__(self) -> Iterator[ResidueKey]:
        return iter(self.residue_ids)

    def __contains__(self, key: object) -> bool:
        return key in self.residue_ids

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)

    @classmethod
    def from_dict(cls, record: Mapping[str, Any]) -> Pocket:
        return cls(**record)


def _model(structure, model_id=None):
    if isinstance(structure, (str, PathLike)):
        structure = read_structure(structure)
    if structure.level == "S":
        if model_id is not None:
            return structure[model_id]
        model = next(iter(structure), None)
        if model is None:
            raise ValueError("Structure contains no models")
        return model
    if structure.level != "M" or (model_id is not None and structure.id != model_id):
        raise ValueError("Expected the selected structure model")
    return structure


def _structure_id(model):
    parent = model.get_parent()
    if parent is None:
        raise ValueError("Model must belong to a Bio.PDB Structure")
    return str(parent.id)


def _resolve(structure, site):
    model = _model(structure, site.model_id)
    if _structure_id(model) != site.structure_id:
        raise ValueError("Pocket belongs to a different structure")
    metadata = model.get_parent().xtra
    if site.source_sha256 is not None and metadata.get("source_sha256") != site.source_sha256:
        raise ValueError("Pocket source checksum mismatch")
    if metadata.get("assembly_id") != site.assembly_id:
        raise ValueError("Pocket belongs to a different biological assembly")
    if metadata.get("residue_frame") != site.residue_frame:
        raise ValueError("Pocket belongs to a different residue frame")
    return model


def _residue_key(residue):
    return residue.get_parent().id, residue.id


def _site(model, keys, **metadata):
    source = model.get_parent().xtra
    return Pocket(tuple(keys), _structure_id(model), model.id, source_sha256=source.get("source_sha256"),
                  assembly_id=source.get("assembly_id"), residue_frame=source.get("residue_frame"), **metadata)
