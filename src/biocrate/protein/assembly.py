"""Build the declared biological assembly of a PDBx/mmCIF entry."""

import re
from itertools import product

from ..io.structure import _read_cif_dict, _source_state, read_structure
from ..io.text import _open
from ._cif import _atom_residues, _rows
from .selection import _copy_residue


def _operations(expression):
    expression = "".join(expression.split())
    groups = re.findall(r"\(([^()]+)\)", expression)
    if groups:
        if "".join(f"({group})" for group in groups) != expression:
            raise ValueError(f"Invalid assembly operation expression: {expression}")
    else:
        groups = [expression]
    operations = []
    for group in groups:
        ids = []
        for item in group.split(","):
            if re.fullmatch(r"\d+-\d+", item):
                start, stop = map(int, item.split("-"))
                if start > stop:
                    raise ValueError(f"Invalid assembly operation range: {item}")
                ids.extend(map(str, range(start, stop + 1)))
            elif item and not any(char in item for char in "()"):
                ids.append(item)
            else:
                raise ValueError(f"Invalid assembly operation expression: {expression}")
        operations.append(ids)
    return product(*operations)


def _operator_table(cif):
    import numpy as np

    fields = tuple(f"matrix[{i}][{j}]" for i in range(1, 4) for j in range(1, 4))
    fields += ("vector[1]", "vector[2]", "vector[3]")
    table = {}
    for key, *components in _rows(cif, "_pdbx_struct_oper_list", ("id", *fields)):
        values = np.asarray(components, dtype=float)
        if key in table or not np.isfinite(values).all():
            raise ValueError(f"Invalid assembly operation: {key}")
        table[key] = values[:9].reshape(3, 3), values[9:]
    return table


def _transform(operators, ids):
    import numpy as np

    matrix, offset = np.eye(3), np.zeros(3)
    for operator in reversed(ids):
        step, shift = operators[operator]
        matrix, offset = step @ matrix, step @ offset + shift
    return matrix.T, offset  # Bio.PDB transforms row vectors.


def read_biological_assembly(path, assembly_id="1", *, structure_id=None):
    """Return (Bio.PDB Structure, generated-chain provenance) for an mmCIF assembly."""
    from Bio.PDB.Chain import Chain
    from Bio.PDB.Model import Model
    from Bio.PDB.Structure import Structure

    assembly_id = str(assembly_id)
    state = _source_state(path)
    source = read_structure(path, structure_id=structure_id)
    with _open(path, "rt") as file:
        cif = _read_cif_dict(file)
    if _source_state(path) != state:
        raise ValueError("Assembly source changed during read")
    generators = list(_rows(cif, "_pdbx_struct_assembly_gen", ("assembly_id", "oper_expression", "asym_id_list")))
    instances = dict.fromkeys((label.strip(), ids) for name, expression, chains in generators if name == assembly_id
                              for ids in _operations(expression) for label in chains.split(","))
    if not instances:
        raise KeyError(f"Assembly not found: {assembly_id}")
    operators = _operator_table(cif)
    templates = {}
    for serial, label, _, key, _ in _atom_residues(cif):
        if key is not None:
            templates.setdefault((serial, label), {})[key] = None
    has_serial = any(serial is not None for serial, _ in templates)
    result = Structure(source.id)
    result.header = source.header.copy()
    result.xtra.update(source.xtra, assembly_id=assembly_id)
    mapping = {}
    transforms = {}
    for position, (label, ids) in enumerate(instances, 1):
        chain_id = f"{label}_{position}"
        transforms[chain_id] = _transform(operators, ids)
        author_ids = sorted({key[0] for (serial, source_label), keys in templates.items()
                             if source_label == label for key in keys})
        if not author_ids:
            raise ValueError(f"Assembly references a chain without usable coordinates: {label}")
        mapping[chain_id] = {"label_asym_id": label, "author_chain_ids": tuple(author_ids), "operations": ids}
    for original in source:
        model = Model(original.id, original.serial_num)
        result.add(model)
        serial = original.serial_num if has_serial else None
        for chain_id, origin in mapping.items():
            keys = templates.get((serial, origin["label_asym_id"]), {})
            if not keys:
                continue
            chain = Chain(chain_id)
            model.add(chain)
            rotation, offset = transforms[chain_id]
            for author, residue in keys:
                copy = _copy_residue(original[author][residue])
                # Distinct author chains can use the same residue number in malformed input.
                chain.add(copy)
            for residue in chain.get_unpacked_list():
                for atom in residue.get_unpacked_list():
                    _transform_atom(atom, rotation, offset)
    result.xtra["assembly_chains"] = mapping
    return result, mapping



def _transform_atom(atom, rotation, offset):
    import numpy as np

    atom.transform(rotation, offset)
    anisou = atom.get_anisou()
    if anisou is not None:
        # MMCIFParser stores the upper triangle of the displacement tensor.
        u11, u12, u13, u22, u23, u33 = anisou
        tensor = np.array([[u11, u12, u13], [u12, u22, u23], [u13, u23, u33]])
        rotated = rotation.T @ tensor @ rotation
        atom.set_anisou(rotated[np.triu_indices(3)].astype(anisou.dtype))
