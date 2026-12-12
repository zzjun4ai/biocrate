"""Select and renumber Bio.PDB structures without mutating inputs."""

from copy import deepcopy
from hashlib import sha256
from os import PathLike

from ..io import read_structure


def select_structure(structure, *, model_id=None, chain_ids=None, residue_ids=None, atom_names=None):
    """Copy selected models, chains, full residue keys and atom names."""
    from Bio.PDB.Chain import Chain
    from Bio.PDB.Model import Model
    from Bio.PDB.Structure import Structure

    original = read_structure(structure) if isinstance(structure, (str, PathLike)) else structure
    if original.level != "S":
        raise ValueError("Expected a Bio.PDB Structure")
    models = list(original) if model_id is None else [original[model_id]]
    chains = None if chain_ids is None else set(chain_ids)
    keys = None if residue_ids is None else set(residue_ids)
    atoms = None if atom_names is None else set(atom_names)
    result = Structure(original.id)
    result.xtra.update(deepcopy(original.xtra))
    if hasattr(original, "header"):
        result.header = deepcopy(original.header)
    atom_selection_changed = False
    for model in models:
        selected = Model(model.id, model.serial_num)
        selected.xtra.update(model.xtra)
        for chain in model:
            if chains is not None and chain.id not in chains:
                continue
            selected_chain = Chain(chain.id)
            selected_chain.xtra.update(chain.xtra)
            for residue in chain:
                if keys is not None and (chain.id, residue.id) not in keys:
                    continue
                copied = _copy_residue(residue)
                if atoms is not None:
                    atom_selection_changed |= _filter_atoms(copied, atoms)
                    if not len(copied):
                        continue
                selected_chain.add(copied)
            if len(selected_chain):
                selected.add(selected_chain)
        result.add(selected)
    if atom_selection_changed:
        _mark_derived_frame(result, ("atom_names", tuple(sorted(atoms))))
    return result


def _filter_atoms(residue, atom_names):
    disordered = residue.is_disordered() == 2
    variants = residue.disordered_get_list() if disordered else (residue,)
    before = residue.resname
    changed = False
    for variant in variants:
        for atom in list(variant):
            if atom.id not in atom_names:
                variant.detach_child(atom.id)
                changed = True
    if disordered and any(len(variant) for variant in variants):
        for variant in variants:
            if not len(variant):
                residue.disordered_remove(variant.resname)
        if before in residue.child_dict:
            residue.disordered_select(before)
    return changed


def _mark_derived_frame(structure, operation):
    previous = structure.xtra.get("residue_frame")
    structure.xtra["residue_frame"] = sha256(repr((previous, operation)).encode()).hexdigest()


def renumber_residues(structure, *, start=1):
    """Number residues independently per chain and model, preserving hetero flags.

    Return a copy and a (model ID, chain ID, old residue ID) to new residue ID mapping.
    """
    from Bio.PDB.Chain import Chain

    result = select_structure(structure)
    mapping = {}
    for model in result:
        for chain in list(model):
            original = list(chain)
            model.detach_child(chain.id)
            selected = Chain(chain.id)
            model.add(selected)
            for number, residue in enumerate(original, start):
                old = residue.id
                new = (old[0], number, " ")
                mapping[model.id, chain.id, old] = new
                chain.detach_child(old)
                if residue.is_disordered() == 2:
                    for variant in residue.disordered_get_list():
                        variant.id = new
                residue.id = new
                selected.add(residue)
    if any(key[2] != new for key, new in mapping.items()):
        _mark_derived_frame(result, ("renumber", tuple(sorted(mapping.items()))))
    return result, mapping



def _copy_residue(residue):
    """Copy a residue while keeping selected alternates attached to the copy."""
    copied = residue.copy()
    if residue.is_disordered() == 2:
        variants = residue.disordered_get_list()
        copies = [copied.disordered_get(variant.resname) for variant in variants]
        copied.disordered_select(residue.resname)
    else:
        variants, copies = [residue], [copied]
    for original, variant in zip(variants, copies):
        for atom in original:
            if atom.is_disordered() == 2:
                variant[atom.id].disordered_select(atom.altloc)
    return copied
