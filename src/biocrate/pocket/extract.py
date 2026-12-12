"""Construct one selection per ligand instance or per explicit query."""

from .geometry import _distances, _ligand_coordinates, _residue_coordinates
from .pocket import _key, _model, _point, _radius, _residue_key, _site


def _ligands(model, ligand_name):
    from Bio.PDB.Polypeptide import is_aa

    for res in model.get_residues():
        if res.id[0].startswith("H_") and not is_aa(res) and (
            ligand_name is None or res.resname.strip() == ligand_name.strip()
        ):
            yield res


def list_ligands(structure, ligand_name=None, *, model_id=None):
    """List hetero residues, excluding water and recognized amino acids."""
    return [_residue_key(r) for r in _ligands(_model(structure, model_id), ligand_name)]


class _PocketSearch:
    def __init__(self, model, exclude=(), *, backend="scan", points=0, radius=0.0):
        import numpy as np
        from Bio.PDB.Polypeptide import is_aa

        if backend not in {"auto", "scan", "kdtree"}:
            raise ValueError("Pocket search backend must be auto, scan or kdtree")
        residues = [r for r in model.get_residues() if is_aa(r) and _residue_key(r) not in exclude]
        coordinates, starts, observed = _residue_coordinates(residues)
        self.keys = [_residue_key(r) for r in observed]
        self.table = coordinates, starts
        self.tree = None
        use_tree = backend == "kdtree" or (
            backend == "auto" and points * len(coordinates) >= 2_000_000 and radius <= 12
        )
        if use_tree and len(coordinates):
            if not np.isfinite(coordinates).all():
                raise ValueError("Non-finite atom coordinates")
            if np.max(np.abs(coordinates)) >= 1e6:
                if backend == "kdtree":
                    raise ValueError("Coordinates are outside the Bio.PDB KD-tree range")
                return
            from Bio.PDB.kdtrees import KDTree

            self.tree = KDTree(coordinates)
            self.residue_indices = np.repeat(np.arange(len(starts)), np.diff(starts, append=len(coordinates)))

    def contacts(self, queries, radius):
        if self.tree is None:
            return tuple((key, float(distance))
                         for key, distance in zip(self.keys, _distances(self.table, queries)) if distance <= radius)
        import numpy as np

        queries = np.ascontiguousarray(queries, dtype=float)
        if queries.ndim != 2 or queries.shape[1] != 3 or not len(queries) or not np.isfinite(queries).all():
            raise ValueError("Expected nonempty finite query coordinates of shape (N, 3)")
        best = {}
        for point in queries:
            for hit in self.tree.search(point, radius):
                index = self.residue_indices[hit.index]
                best[index] = min(best.get(index, float("inf")), hit.radius)
        return tuple((self.keys[i], best[i]) for i in sorted(best))


def _contact_site(model, search, queries, radius, **metadata):
    contacts = search.contacts(queries, radius)
    return _site(model, (key for key, _ in contacts), radius=radius, contact_distances=contacts, **metadata)


def extract_ligand_pocket(structure, ligand_id, radius=4.5, *, model_id=None):
    model = _model(structure, model_id)
    ligand_id = _key(ligand_id)
    queries = _ligand_coordinates(model, ligand_id)
    return _contact_site(model, _PocketSearch(model, {ligand_id}), queries, _radius(radius),
                         ligand_id=ligand_id, source="ligand")


def extract_ligand_pockets(structure, ligand_name=None, radius=4.5, *, model_id=None, backend="auto"):
    """One heavy-atom neighborhood per ligand, in model order."""
    model = _model(structure, model_id)
    radius = _radius(radius)
    keys = [_residue_key(r) for r in _ligands(model, ligand_name)]
    if not keys:
        return []
    queries = [_ligand_coordinates(model, key) for key in keys]
    search = _PocketSearch(model, backend=backend, points=sum(map(len, queries)), radius=radius)
    return [_contact_site(model, search, points, radius, ligand_id=key, source="ligand")
            for key, points in zip(keys, queries)]


def extract_center_pocket(structure, center, radius, *, model_id=None):
    model = _model(structure, model_id)
    return _center_pocket(model, _PocketSearch(model), center, radius)


def _center_pocket(model, search, center, radius, **metadata):
    center = _point(center)
    return _contact_site(model, search, [center], _radius(radius), center=center, source="center", **metadata)


def extract_center_pockets(structure, centers, radius, *, model_id=None, backend="auto"):
    """Search many centers against one coordinate table, preserving input order."""
    model = _model(structure, model_id)
    centers = tuple(map(_point, centers))
    radius = _radius(radius)
    search = _PocketSearch(model, backend=backend, points=len(centers), radius=radius)
    return [_center_pocket(model, search, center, radius) for center in centers]


def extract_residue_pocket(structure, residue_ids, *, model_id=None):
    model = _model(structure, model_id)
    site = _site(model, residue_ids, source="residues")
    for chain, rid in site:
        model[chain][rid]
    return site


def extract_atom_pocket(structure, coordinates, radius, *, model_id=None):
    """Select amino acid residues near an (N, 3) array of query coordinates."""
    model = _model(structure, model_id)
    return _contact_site(model, _PocketSearch(model), coordinates, _radius(radius), source="atoms")


def extract_site_pocket(structure, residue_ids, radius, *, model_id=None):
    """Select the specified residues and amino acids near their heavy atoms."""
    from dataclasses import replace

    from .operations import expand_pocket

    model = _model(structure, model_id)
    return replace(expand_pocket(model, extract_residue_pocket(model, residue_ids), radius), source="site", radius=radius)
