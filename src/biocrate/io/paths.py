import os
import uuid
from os import PathLike
from pathlib import Path


def make_dir(path: str | PathLike):
    return Path(path).mkdir(parents=True, exist_ok=True)


def file_stem(path: str | PathLike):
    return Path(path).stem


def generate_uuid():
    return uuid.uuid4().hex


def list_files_recursive(folder):
    filepath_list = []
    for root, _, files in os.walk(folder):
        for file in files:
            filepath_list.append(os.path.join(root, file))
    return filepath_list


def uniprot_id_to_path(accession, directory_only=False, extension="cif"):
    if directory_only:
        return os.path.join(accession[:2], accession[2:4], accession[4:6], accession)
    return os.path.join(accession[:2], accession[2:4], accession[4:6], f"{accession}.{extension}")


def pdb_id_to_path(pdb_id, directory_only=False, extension="cif"):
    if directory_only:
        return os.path.join(pdb_id[1:3], pdb_id)
    return os.path.join(pdb_id[1:3], f"{pdb_id}.{extension}")



def file_sha256(path):
    """Return the SHA-256 of the raw bytes, including compressed bytes for gzip files."""
    from hashlib import sha256

    digest = sha256()
    with open(path, "rb") as file:
        for block in iter(lambda: file.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()
