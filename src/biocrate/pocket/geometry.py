"""Heavy-atom geometry in angstroms. Use the selected Bio.PDB conformers."""

from math import dist

from .._native import _C
from ..core.constants import HYDROGEN_ELEMENT_SYMBOLS
from ..protein._roles import is_protein
from .pocket import _point, _radius, _resolve


def get_residues(structure, site):
    model = _resolve(structure, site)
    return [model[chain][rid] for chain, rid in site]


def _atoms(residues, heavy_only=True):
    return [a for res in residues for a in res if not heavy_only or a.element not in HYDROGEN_ELEMENT_SYMBOLS]


def get_atoms(structure, site, *, heavy_only=True):
    return _atoms(get_residues(structure, site), heavy_only)


def _coordinates(atoms):
    import numpy as np

    return np.asarray([a.coord for a in atoms], dtype=float).reshape(-1, 3)


def get_atom_coordinates(structure, site, *, heavy_only=True):
    return _coordinates(get_atoms(structure, site, heavy_only=heavy_only))


def get_ca_coordinates(structure, site):
    """Return protein C-alpha coordinates in selection order."""
    return _coordinates(r["CA"] for r in get_residues(structure, site) if is_protein(r) and "CA" in r)


def _nonempty(coords):
    if not len(coords):
        raise ValueError("Expected at least one heavy atom")
    return coords


def get_centroid(structure, site):
    return _nonempty(get_atom_coordinates(structure, site)).mean(axis=0)


def get_bounding_box(structure, site):
    coords = _nonempty(get_atom_coordinates(structure, site))
    return coords.min(axis=0), coords.max(axis=0)


def get_radius(structure, site, *, center=None):
    """Greatest heavy-atom distance from the centroid or an explicit point."""
    import numpy as np

    coords = _nonempty(get_atom_coordinates(structure, site))
    origin = coords.mean(axis=0) if center is None else _point(center)
    return float(np.linalg.norm(coords - origin, axis=1).max())


def get_center_distance(left, right):
    """Distance between supplied centers in the same frame."""
    from .operations import _check_frame

    _check_frame(left, right)
    if left.center is None or right.center is None:
        raise ValueError("Both pockets must have an explicit center")
    return dist(left.center, right.center)


def _minimum_distances(coords, queries):
    import numpy as np

    queries = np.ascontiguousarray(queries, dtype=float)
    if queries.ndim != 2 or queries.shape[1] != 3 or not np.isfinite(queries).all():
        raise ValueError("Expected finite query coordinates of shape (N, 3)")
    _nonempty(queries)
    if not np.isfinite(coords).all():
        raise ValueError("Non-finite atom coordinates")
    if _C is not None:
        return np.frombuffer(_C.min_distances(coords, queries), dtype=np.float64)
    # Bound memory even for large site expansions.
    result = np.full(len(coords), np.inf)
    for point in queries:
        delta = coords - point
        np.minimum(result, np.einsum("ij,ij->i", delta, delta), out=result)
    return np.sqrt(result)


def _residue_coordinates(residues):
    import numpy as np

    atoms, starts, observed = [], [], []
    for residue in residues:
        heavy = _atoms([residue])
        if heavy:
            starts.append(len(atoms))
            observed.append(residue)
            atoms.extend(heavy)
    return _coordinates(atoms), np.asarray(starts, dtype=np.intp), observed


def _distances(table, queries):
    import numpy as np

    coords, starts = table
    return np.minimum.reduceat(_minimum_distances(coords, queries), starts)


def _ligand_coordinates(model, key):
    if key is None:
        raise ValueError("A ligand instance is required")
    return _nonempty(_coordinates(_atoms([model[key[0]][key[1]]])))


def get_residue_distances(structure, site, coordinates=None):
    """Minimum distance per residue to query points or, by default, the associated ligand."""
    model = _resolve(structure, site)
    if coordinates is None:
        coordinates = _ligand_coordinates(model, site.ligand_id)
    from .pocket import _residue_key

    coords, starts, residues = _residue_coordinates(get_residues(model, site))
    values = dict(zip(map(_residue_key, residues), map(float, _distances((coords, starts), coordinates))))
    return {k: values.get(k) for k in site}


def get_ligand_contacts(structure, site, cutoff=4.5):
    """Return contacting residue keys and their shortest ligand distances."""
    _radius(cutoff)
    return {k: d for k, d in get_residue_distances(structure, site).items() if d is not None and d <= cutoff}



def get_residue_sasa(structure, site):
    """Return solvent-accessible area (Å²) per selected residue in the full model."""
    return get_residue_sasa_many(structure, (site,))[0]


def get_residue_sasa_many(structure, sites):
    """Return one residue-area dictionary per pocket. Compute SASA once per model."""
    from os import PathLike

    from Bio.PDB.SASA import ShrakeRupley

    from ..io import read_structure
    from ..protein import select_structure

    if isinstance(structure, (str, PathLike)):
        structure = read_structure(structure)
    computed = {}
    output = []
    for site in sites:
        model = _resolve(structure, site)
        if not len(site):
            output.append({})
            continue
        if model.id not in computed:
            copy = select_structure(model.get_parent(), model_id=model.id)[model.id]
            ShrakeRupley().compute(copy, level="R")
            computed[model.id] = copy
        copy = computed[model.id]
        output.append({(chain, rid): float(copy[chain][rid].sasa) for chain, rid in site})
    return output
