"""Residue membership is determined by the source entity before chemical identity."""

from ._cif import _atom_residues, _present


def _fallback(name, flag):
    from Bio.PDB.Polypeptide import is_aa

    if flag == "W" or name in {"HOH", "WAT", "DOD"}:
        return "other"
    if flag.startswith("H_") and (not is_aa(name) or is_aa(name, standard=True)):
        return "ligand"
    return "protein" if is_aa(name) else "other"


def role(residue):
    return residue.xtra.get("biocrate_role") or _fallback(residue.resname, residue.id[0])


def is_protein(residue):
    return role(residue) == "protein"


def cif_roles(cif, types=None):
    def pairs(left, right):
        return zip(cif.get(left, ()), cif.get(right, ()))

    entities = dict(pairs("_entity.id", "_entity.type"))
    polymers = dict(pairs("_entity_poly.entity_id", "_entity_poly.type"))
    labels = dict(pairs("_struct_asym.id", "_struct_asym.entity_id"))
    for label, entity in pairs("_atom_site.label_asym_id", "_atom_site.label_entity_id"):
        if label not in labels and _present(entity):
            labels[label] = entity
    roles = {}
    for label, entity in labels.items():
        if types is not None:
            if _present(polymers.get(entity)):
                types[label] = polymers[entity]
            elif entities.get(entity) == "branched":
                types[label] = "branched"
        if _present(polymers.get(entity)):
            roles[label] = "protein" if polymers[entity].startswith("polypeptide") else "other"
        elif entities.get(entity) == "non-polymer":
            roles[label] = "ligand"
        elif entities.get(entity) == "polymer":
            roles[label] = "polymer"
        elif entities.get(entity) in {"water", "branched"}:
            roles[label] = "other"
    return roles


def cif_role(roles, label, position, name, flag):
    if label in roles and roles[label] != "polymer":
        return roles[label]
    if position is not None or roles.get(label) == "polymer":
        flag = " "
    return _fallback(name, flag)


def annotate_cif(structure, cif):
    types = {}
    roles = cif_roles(cif, types)
    models = {m.serial_num: m for m in structure}
    for serial, label, position, key, name in _atom_residues(cif):
        if key is None:
            continue
        model = models[serial] if serial is not None else structure[0]
        chain, rid = key
        residue = model[chain][rid]
        if residue.is_disordered() == 2:
            residue = residue.disordered_get(name)
        residue.xtra.update(biocrate_asym=label, biocrate_position=position)
        if label in types:
            residue.xtra["biocrate_polymer"] = types[label]
        residue.xtra["biocrate_role"] = cif_role(roles, label, position, name, rid[0])


def annotate_pdb(structure, lines):
    from Bio.PDB.Polypeptide import is_aa

    import json

    saved = {}
    sequences, modified, polymer = {}, {}, set()
    sugars, links = set(), []
    terminated, after_ter = set(), set()
    for line in lines:
        if line.startswith("REMARK 999 BIOCRATE "):
            i, chain, flag, number, ins, name, kind = json.loads(line[20:])
            if kind not in {"protein", "ligand", "other"}:
                raise ValueError("Invalid PDB residue role")
            saved[i, chain, (flag, number, ins), name] = kind
        elif line.startswith("HETNAM") and ("PYRANOSE" in line or "FURANOSE" in line):
            sugars.add(line[11:14].strip())
        elif line.startswith("LINK  ") and len(line) >= 57:
            links.append([(line[i+4], line[i+5:i+9].strip(), line[i+9], line[i:i+3].strip())
                          for i in (17, 47)])
        elif line.startswith("SEQRES") and len(line) > 19:
            sequences.setdefault(line[11], set()).update(line[19:70].split())
        elif line.startswith("MODRES") and len(line) >= 27:
            key = line[16], line[18:22].strip(), line[22], line[12:15].strip()
            modified[key] = "protein" if is_aa(line[24:27].strip()) else "other"
        elif line.startswith("MODEL "):
            terminated.clear()
        elif line.startswith("TER   ") and len(line) > 21:
            terminated.add(line[21])
        elif line.startswith("HETATM") and len(line) >= 27:
            chain, name = line[21], line[17:20].strip()
            key = chain, line[22:26].strip(), line[26], name
            if chain in terminated:
                after_ter.add(key)
            elif name in sequences.get(chain, ()) and not is_aa(name, standard=True):
                polymer.add(key)

    # Legacy PDB has no branched entity table. Require linked sugar names on both sides.
    linked_sugars = {k for pair in links if all(k[3] in sugars for k in pair) for k in pair}
    peptides = {chain for chain, names in sequences.items() if any(is_aa(n) for n in names)}
    for residue in structure.get_residues():
        flag, number, ins = residue.id
        chain = residue.parent.id
        key = chain, str(number), ins, residue.resname
        if key in linked_sugars:
            residue.xtra["biocrate_polymer"] = "branched"
        if key in linked_sugars or residue.resname == "DOD":
            residue.xtra["biocrate_role"] = "other"
        elif key in modified:
            residue.xtra["biocrate_role"] = modified[key]
        elif key in polymer or (flag == " " and chain in sequences):
            residue.xtra["biocrate_role"] = "protein" if chain in peptides else "other"
        elif flag.startswith("H_") and (chain in sequences or key in after_ter):
            residue.xtra["biocrate_role"] = "ligand"

    for (i, chain, rid, name), kind in saved.items():
        residue = structure[i][chain][rid]
        if residue.is_disordered() == 2:
            residue = residue.disordered_get(name)
        if residue.resname != name:
            raise ValueError("PDB role does not match residue")
        residue.xtra["biocrate_role"] = kind
