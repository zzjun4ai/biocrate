from os import PathLike

from .text import _atomic_path, _open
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


def _molecule_blocks(handle, fmt):
    # pybel.readfile stops at the first bad record as if it had reached EOF.
    block = []
    for line in handle:
        if fmt == "mol2" and line.strip() == "@<TRIPOS>MOLECULE" and block:
            if any(s.strip() and not s.startswith("#") for s in block):
                yield "".join(block)
            block = []
        block.append(line)
        if fmt == "sdf" and line.strip() == "$$$$":
            yield "".join(block)
            block = []
    if any(s.strip() for s in block):
        yield "".join(block)


def _convert_molecules(source, destination, input_format, output_format):
    from openbabel import pybel

    with _atomic_path(destination) as temp:
        with _open(source, "rt") as handle, _open(temp, "wt") as out:
            count = 0
            for count, block in enumerate(_molecule_blocks(handle, input_format), 1):
                try:
                    mol = pybel.readstring(input_format, block)
                except OSError as exc:
                    raise ValueError(f"Invalid {input_format} record {count}") from exc
                text = mol.write(output_format)
                if not text or not mol.OBMol.NumAtoms():
                    raise ValueError(f"Cannot convert molecule {count}")
                out.write(text)
            if not count:
                raise ValueError("No molecules to convert")


def sdf_to_mol2(sdf_file: str | PathLike, mol2_file: str | PathLike) -> None:
    _convert_molecules(sdf_file, mol2_file, "sdf", "mol2")


def mol2_to_sdf(mol2_file: str | PathLike, sdf_file: str | PathLike) -> None:
    _convert_molecules(mol2_file, sdf_file, "mol2", "sdf")


def _convert_fasta(source, destination, fmt, molecule_type=None):
    from Bio import SeqIO
    from ..core.constants import DNA_IUPAC_ALPHABET, RNA_IUPAC_ALPHABET, STANDARD_AMINO_ACIDS

    alphabets = {"DNA": DNA_IUPAC_ALPHABET, "RNA": RNA_IUPAC_ALPHABET,
                 "protein": STANDARD_AMINO_ACIDS + "BJOUXZ*"}

    def records(handle):
        for record in SeqIO.parse(handle, "fasta"):
            if fmt in ("embl", "nexus"):
                if molecule_type not in alphabets or set(str(record.seq).upper()) - set(alphabets[molecule_type] + "-."):
                    raise ValueError(f"Check molecule_type={molecule_type!r} for {record.id}")
                record.annotations["molecule_type"] = molecule_type
            yield record

    with _atomic_path(destination) as temp:
        with _open(source, "rt") as handle, _open(temp, "wt") as out:
            if not SeqIO.write(records(handle), out, fmt):
                raise ValueError("Empty FASTA input")


def fasta_to_embl(fasta_file: str | PathLike, embl_file: str | PathLike, *, molecule_type="DNA") -> None:
    """Specify DNA, RNA or protein explicitly when the sequence alphabet is ambiguous."""
    _convert_fasta(fasta_file, embl_file, "embl", molecule_type)


def fasta_to_phylip(fasta_file: str | PathLike, phylip_file: str | PathLike) -> None:
    _convert_fasta(fasta_file, phylip_file, "phylip-relaxed")


def fasta_to_nexus(fasta_file: str | PathLike, nexus_file: str | PathLike, *, molecule_type="DNA") -> None:
    _convert_fasta(fasta_file, nexus_file, "nexus", molecule_type)


def fasta_to_stockholm(fasta_file: str | PathLike, stockholm_file: str | PathLike) -> None:
    _convert_fasta(fasta_file, stockholm_file, "stockholm")
