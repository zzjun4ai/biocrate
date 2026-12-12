"""Selection operations deliberately clear geometry and scores when membership changes."""

from collections import Counter

from ..protein.selection import _copy_residue

from .geometry import get_atom_coordinates, get_residues
from .pocket import Pocket, _radius, _resolve


def _frame(site):
    return site.structure_id, site.model_id, site.source_sha256, site.assembly_id, site.residue_frame


def _check_frame(left, right):
    if _frame(left) != _frame(right):
        raise ValueError("Pockets must refer to the same structure, model, source and assembly")


def _selection(site, keys, source):
    return Pocket(tuple(keys), site.structure_id, site.model_id, source=source, source_sha256=site.source_sha256,
                  assembly_id=site.assembly_id, altloc_policy=site.altloc_policy, residue_frame=site.residue_frame)


def merge_pockets(sites):
    sites = iter(sites)
    first = next(sites, None)
    if first is None:
        raise ValueError("Expected at least one pocket")
    keys = list(first)
    for site in sites:
        _check_frame(first, site)
        keys.extend(site)
    return _selection(first, keys, "union")


def intersect_pockets(left, right):
    _check_frame(left, right)
    keys = set(right)
    return _selection(left, (k for k in left if k in keys), "intersection")


def subtract_pockets(left, right):
    _check_frame(left, right)
    keys = set(right)
    return _selection(left, (k for k in left if k not in keys), "difference")


def expand_pocket(structure, site, radius):
    from .extract import extract_atom_pocket

    model = _resolve(structure, site)
    coordinates = get_atom_coordinates(model, site)
    _radius(radius)
    if not len(coordinates):
        return _selection(site, site, "expanded")
    neighbors = extract_atom_pocket(model, coordinates, radius)
    return _selection(site, (*site, *neighbors), "expanded")


def filter_pocket(structure, site, *, chain_ids=None, residue_names=None):
    chains = None if chain_ids is None else set(chain_ids)
    names = None if residue_names is None else set(residue_names)
    keys = (k for k, r in zip(site, get_residues(structure, site))
            if (chains is None or k[0] in chains) and (names is None or r.resname in names))
    return _selection(site, keys, "filtered")


def split_by_chain(site):
    keys = {}
    for key in site:
        keys.setdefault(key[0], []).append(key)
    return {chain: _selection(site, residues, "chain") for chain, residues in keys.items()}


def deduplicate_pockets(sites):
    """Keep the first pocket per structure, model and residue set."""
    unique = {}
    for site in sites:
        unique.setdefault((_frame(site), frozenset(site)), site)
    return list(unique.values())


def get_residue_overlap(left, right):
    _check_frame(left, right)
    shared = tuple(intersect_pockets(left, right))
    return {"residue_ids": shared, "left_fraction": len(shared) / len(left) if len(left) else None,
            "right_fraction": len(shared) / len(right) if len(right) else None}


def count_residue_names(structure, site):
    return dict(Counter(r.resname for r in get_residues(structure, site)))


def extract_structure(structure, site, *, include_ligand=False):
    """Copy selected residues into an independent Bio.PDB Structure."""
    from Bio.PDB.Chain import Chain
    from Bio.PDB.Model import Model
    from Bio.PDB.Structure import Structure

    model = _resolve(structure, site)
    residues = get_residues(model, site)
    if include_ligand and site.ligand_id is not None and site.ligand_id not in site:
        chain, rid = site.ligand_id
        residues.append(model[chain][rid])
    result = Structure(site.structure_id)
    original = model.get_parent()
    result.xtra.update(original.xtra)
    if hasattr(original, "header"):
        result.header = original.header.copy()
    selected = Model(model.id, model.serial_num)
    result.add(selected)
    for res in residues:
        chain = res.get_parent().id
        if chain not in selected:
            selected.add(Chain(chain))
        selected[chain].add(_copy_residue(res))
    return result
