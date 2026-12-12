from os import PathLike

from .fasta import read_fasta, write_fasta
from .json import read_json, write_json
from .structure import _read_structure, _write_structure


def json_to_fasta(json_file: str | PathLike, fasta_file: str | PathLike) -> None:
    write_fasta(fasta_file, read_json(json_file))


def fasta_to_json(fasta_file: str | PathLike, json_file: str | PathLike) -> None:
    records = read_fasta(fasta_file)
    write_json(json_file, records)


def _structure_to_fasta(source, destination, ext, standard):
    from ..protein import extract_sequences

    chains = extract_sequences(_read_structure(source, ext), standard=standard)
    if not chains:
        raise ValueError("No observed protein chains")
    # PDB permits a blank chain ID. FASTA requires a nonempty title.
    if any(not chain.strip() for chain in chains):
        if "unnamed" in chains:
            raise ValueError("Ambiguous FASTA header for blank chain ID")
        chains = {chain.strip() or "unnamed": seq for chain, seq in chains.items()}
    write_fasta(destination, chains)


def pdb_to_fasta(pdb_file, fasta_file, *, standard=False):
    """Write one FASTA record per observed protein chain in the first PDB model."""
    _structure_to_fasta(pdb_file, fasta_file, ".pdb", standard)


def mmcif_to_fasta(mmcif_file, fasta_file, *, standard=False):
    """Write one FASTA record per observed protein chain in the first mmCIF model."""
    _structure_to_fasta(mmcif_file, fasta_file, ".cif", standard)


def pdb_to_mmcif(pdb_file: str | PathLike, mmcif_file: str | PathLike) -> None:
    _write_structure(_read_structure(pdb_file, ".pdb"), mmcif_file, ".cif")


def mmcif_to_pdb(mmcif_file: str | PathLike, pdb_file: str | PathLike) -> None:
    _write_structure(_read_structure(mmcif_file, ".cif"), pdb_file, ".pdb")


def sdf_to_mol2(sdf_file: str | PathLike, mol2_file: str | PathLike) -> None:
    from openbabel import pybel  # type: ignore

    output = pybel.Outputfile("mol2", str(mol2_file), overwrite=True)
    for mol in pybel.readfile("sdf", str(sdf_file)):
        output.write(mol)
    output.close()


def mol2_to_sdf(mol2_file: str | PathLike, sdf_file: str | PathLike) -> None:
    from openbabel import pybel  # type: ignore

    output = pybel.Outputfile("sdf", str(sdf_file), overwrite=True)
    for mol in pybel.readfile("mol2", str(mol2_file)):
        output.write(mol)
    output.close()


def fasta_to_embl(fasta_file: str | PathLike, embl_file: str | PathLike) -> None:
    from Bio import SeqIO

    records = list(SeqIO.parse(str(fasta_file), "fasta"))
    for record in records:
        if not record.annotations.get("molecule_type"):
            record.annotations["molecule_type"] = "DNA"  # 默认为 DNA
    SeqIO.write(records, str(embl_file), "embl")


def fasta_to_phylip(fasta_file: str | PathLike, phylip_file: str | PathLike) -> None:
    from Bio import SeqIO

    records = SeqIO.parse(str(fasta_file), "fasta")
    SeqIO.write(records, str(phylip_file), "phylip-relaxed")


def fasta_to_nexus(fasta_file: str | PathLike, nexus_file: str | PathLike, *, molecule_type="DNA") -> None:
    from Bio import AlignIO

    alignment = AlignIO.read(str(fasta_file), "fasta")
    for record in alignment:
        record.annotations["molecule_type"] = molecule_type
    AlignIO.write(alignment, str(nexus_file), "nexus")


def fasta_to_stockholm(fasta_file: str | PathLike, stockholm_file: str | PathLike) -> None:
    from Bio import SeqIO

    records = SeqIO.parse(str(fasta_file), "fasta")
    SeqIO.write(records, str(stockholm_file), "stockholm")
