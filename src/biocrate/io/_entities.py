"""Keep residue membership when Bio.PDB writes coordinate-only structures."""

from Bio.PDB import MMCIFIO

from ..protein._roles import _fallback, role


def write_role_remarks(structure, handle):
    # Standard PDB coordinate records alone cannot distinguish e.g. free and chain-bound ORN.
    import json

    for i, model in enumerate(structure):
        for chain in model:
            for r in chain.get_unpacked_list():
                flag, number, ins = r.id
                kind = role(r)
                if kind != _fallback(r.resname, flag):
                    fields = [i, chain.id, flag, number, ins, r.resname, kind]
                    handle.write("REMARK 999 BIOCRATE " + json.dumps(fields, separators=(",", ":")) + "\n")


class EntityWriter(MMCIFIO):
    def _save_dict(self, out_file):
        # MMCIFIO assigns a new asym ID at each ATOM/HETATM transition.
        # Regroup by source chain and entity before serializing the atom table.
        table = self.dic
        entities, chains = {}, {}
        labels, ids, positions = [], [], []
        for model in self.structure:
            for chain in model:
                observed = {}
                for r in chain.get_unpacked_list():
                    kind = role(r)
                    if kind == "protein":
                        entity = r.xtra.get("biocrate_polymer", "polypeptide(L)")
                    elif kind == "ligand":
                        entity = "non-polymer"
                    elif r.id[0] == "W" or r.resname == "DOD":
                        entity = "water"
                    else:
                        entity = r.xtra.get("biocrate_polymer", "other")
                    polymer = entity not in {"non-polymer", "water", "branched"}
                    source = r.xtra.get("biocrate_asym")
                    unit = (chain.id, source, entity, r.id if entity == "non-polymer" else None)
                    key = (entity, r.resname) if entity == "non-polymer" else (entity, chain.id, source)
                    eid = entities.setdefault(key, str(len(entities) + 1))
                    if unit not in chains:
                        chains[unit] = (self._get_label_asym_id(len(chains) + 1), eid)
                    position = "."
                    if polymer:
                        numbers = observed.setdefault(unit, {})
                        position = str(r.xtra.get("biocrate_position") or numbers.setdefault(r.id, len(numbers) + 1))
                    n = len(r.get_unpacked_list())
                    labels.extend([chains[unit][0]] * n)
                    ids.extend([eid] * n)
                    positions.extend([position] * n)
        if len(ids) != len(table["_atom_site.id"]):
            raise ValueError("Atom and entity row counts differ")
        table["_atom_site.label_asym_id"] = labels
        table["_atom_site.label_entity_id"] = ids
        table["_atom_site.label_seq_id"] = positions
        for key, eid in entities.items():
            kind = key[0]
            if kind not in {"non-polymer", "water", "branched"}:
                table["_entity_poly.entity_id"].append(eid)
                table["_entity_poly.type"].append(kind)
                kind = "polymer"
            table["_entity.id"].append(eid)
            table["_entity.type"].append(kind)
        for label, eid in chains.values():
            table["_struct_asym.id"].append(label)
            table["_struct_asym.entity_id"].append(eid)
        super()._save_dict(out_file)
