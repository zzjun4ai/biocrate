"""File I/O. Readers return values, iterators stream, writers take the destination first."""

from .converters import (
    fasta_to_embl, fasta_to_json, fasta_to_nexus, fasta_to_phylip, fasta_to_stockholm,
    json_to_fasta, mmcif_to_fasta, mmcif_to_pdb, mol2_to_sdf, pdb_to_fasta, pdb_to_mmcif,
    sdf_to_mol2,
)
from .fasta import iter_fasta, read_fasta, write_fasta
from .index import (index_fasta, index_jsonl, open_indexed_file, read_indexed_fasta, read_indexed_jsonl, write_file_index)
from .json import append_jsonl, append_jsonl_many, iter_jsonl, read_json, write_json, write_jsonl
from .parquet import read_parquet, write_parquet
from .paths import file_sha256, file_stem, generate_uuid, list_files_recursive, make_dir, pdb_id_to_path, uniprot_id_to_path
from .sdf import iter_sdf, read_sdf, write_sdf
from .storage import iter_lmdb, iter_lmdb_items, read_lmdb, read_lmdb_many, read_pickle, write_lmdb, write_pickle
from .structure import read_structure, write_structure
from .tables import iter_csv, iter_tsv, write_csv, write_tsv
from .text import append_text, iter_lines, read_lines, read_text, write_lines, write_text
from ..sequence.qc import iter_fastq, write_fastq

__all__ = [
    "index_fasta", "index_jsonl", "open_indexed_file", "write_file_index", "read_indexed_fasta", "read_indexed_jsonl",
    "iter_fasta", "read_fasta", "write_fasta", "iter_fastq", "write_fastq", "iter_sdf", "read_sdf", "write_sdf",
    "read_json", "write_json", "iter_jsonl", "write_jsonl", "append_jsonl", "append_jsonl_many",
    "iter_csv", "iter_tsv", "write_csv", "write_tsv", "read_parquet", "write_parquet",
    "iter_lmdb", "iter_lmdb_items", "read_lmdb", "read_lmdb_many", "write_lmdb", "read_pickle", "write_pickle", "read_structure", "write_structure",
    "read_text", "write_text", "append_text", "iter_lines", "read_lines", "write_lines",
    "file_sha256", "file_stem", "generate_uuid", "list_files_recursive", "make_dir", "pdb_id_to_path", "uniprot_id_to_path",
    "fasta_to_embl", "fasta_to_json", "fasta_to_nexus", "fasta_to_phylip", "fasta_to_stockholm",
    "json_to_fasta", "mmcif_to_fasta", "mmcif_to_pdb", "mol2_to_sdf", "pdb_to_fasta", "pdb_to_mmcif",
    "sdf_to_mol2",
]
