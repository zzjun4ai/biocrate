"""Preserve a shared blank-altloc atom alongside explicit residue variants."""

from Bio.PDB.Residue import DisorderedResidue
from Bio.PDB.StructureBuilder import StructureBuilder


class StructureReader(StructureBuilder):
    def __init__(self):
        super().__init__()
        self._shared = []

    def init_residue(self, resname, field, resseq, icode):
        key = field, resseq, icode
        if field == " " and key in self.chain:
            previous = self.chain[key]
            if previous.is_disordered() == 1 and previous.resname != resname:
                shared = [a for a in previous.get_unpacked_list() if a.altloc == " "]
                if shared and all(a.occupancy == 1 for a in shared):
                    # Bio.PDB normally rejects this mixed occupancy pattern (e.g. 1EJG).
                    self.chain.detach_child(key)
                    variants = DisorderedResidue(key)
                    self.chain.add(variants)
                    variants.disordered_add(previous)
                    self._shared.append((variants, previous.resname))
        super().init_residue(resname, field, resseq, icode)

    def get_structure(self):
        for variants, original in self._shared:
            variants.disordered_select(original)
        return super().get_structure()
