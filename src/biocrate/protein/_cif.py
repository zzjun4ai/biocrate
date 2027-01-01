"""Shared mmCIF category and residue decoding."""

WATER_RESIDUE_NAMES = frozenset({"HOH", "WAT"})


def _rows(cif, category, fields, *, optional=()):
    size = next((len(cif[f"{category}.{field}"]) for field in fields if f"{category}.{field}" in cif), 0)
    if not size:
        return iter(())
    columns = []
    for field in fields:
        key = f"{category}.{field}"
        if field in optional and key not in cif:
            columns.append([None] * size)
        else:
            columns.append(cif[key])
    return zip(*columns, strict=True)


def _present(value):
    return value not in (None, "?", ".", "")


def _residue_key(chain, comp, number, insertion, group="ATOM"):
    if not _present(chain) or not _present(number):
        return None
    flag = " "
    if group == "HETATM":
        flag = "W" if comp in WATER_RESIDUE_NAMES else f"H_{comp}"
    return chain, (flag, int(number), insertion if _present(insertion) else " ")


_ATOM_RESIDUE_FIELDS = ("pdbx_PDB_model_num", "label_asym_id", "label_seq_id", "auth_asym_id", "auth_seq_id",
              "pdbx_PDB_ins_code", "label_comp_id", "group_PDB", "pdbx_sifts_xref_db_acc", "pdbx_sifts_xref_db_num")


def _atom_residues(cif):
    optional = ("pdbx_PDB_model_num", "label_seq_id", "auth_seq_id", "pdbx_sifts_xref_db_acc", "pdbx_sifts_xref_db_num")
    residues = {}
    for model, label, label_num, author, author_num, insertion, comp, group, acc, position in \
            _rows(cif, "_atom_site", _ATOM_RESIDUE_FIELDS, optional=optional):
        serial = int(model) if _present(model) else None
        label_id = int(label_num) if _present(label_num) else None
        key = _residue_key(author, comp, author_num if author_num is not None else label_num, insertion, group)
        candidates = residues.setdefault((serial, label, label_id, key, comp), set())
        if _present(acc) and _present(position):
            candidates.add((acc, int(position)))
    return residues
