"""Compare release paths with the same inputs and assert equality before timing."""

from argparse import ArgumentParser
from contextlib import contextmanager
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from bench_structure import measure
from biocrate import HAS_C, data, io, pocket, sequence
from biocrate.data import pairs
from biocrate.io import index, structure
from biocrate.sequence import editing, qc


@contextmanager
def python_path(module):
    previous = module._C
    module._C = None
    try:
        yield
    finally:
        module._C = previous


def compare(label, module, function):
    def fallback():
        with python_path(module):
            return function()

    assert function() == fallback()
    measure(label, function, fallback)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--scratch", type=Path)
    parser.add_argument("--fastq", type=Path)
    parser.add_argument("--sifts", type=Path)
    parser.add_argument("--pocket-structure", type=Path)
    parser.add_argument("--rhea-crossrefs", type=Path)
    args = parser.parse_args()
    if not HAS_C:
        parser.error("The biocrate C extension is required")

    with TemporaryDirectory(dir=args.scratch) as name:
        path = Path(name) / "index.fa"
        with path.open("wb") as file:
            lines = (b"ACGT" * 20 + b"\n") * 5
            for i in range(100_000):
                file.write(f">seq{i} title\n".encode() + lines)

        def offsets_and_checksum():
            digest = sha256()
            with path.open("rb") as file:
                offsets = index._scan(file, "fasta", digest)
            return offsets, digest.digest()

        compare("FASTA index, 100k entries with source checksum", index, offsets_and_checksum)

    sample = "ACDEfg--HIKL\nMNPQRSTVWY " * 21 + "*"
    compare("Sequence cleanup, 5k entries and positions", editing,
            lambda: [sequence.clean_sequence(sample, remove_gaps=True, remove_terminal_stop=True) for _ in range(5000)])

    if args.fastq:
        from biocrate.io.text import _open

        def read_legacy(path, *, full_header=False):
            with _open(path, "rt") as handle:
                yield from qc._iter_fastq_text(handle, full_header)

        def previous_fastq():
            with patch.object(qc, "iter_fastq", read_legacy):
                return qc.fastq_stats(args.fastq)

        current_fastq = lambda: qc.fastq_stats(args.fastq)
        assert current_fastq() == previous_fastq()
        measure("FASTQ stats including reading", current_fastq, previous_fastq)
    if args.sifts:
        fields = tuple("_atom_site." + col for col in (
            "pdbx_PDB_model_num", "auth_asym_id", "auth_seq_id", "pdbx_PDB_ins_code",
            "pdbx_sifts_xref_db_acc", "pdbx_sifts_xref_db_num",
        ))

        def native_columns():
            with args.sifts.open(encoding="utf-8") as handle:
                return structure._read_cif_columns(handle, fields)

        def all_columns():
            with args.sifts.open(encoding="utf-8") as handle:
                document = structure._read_cif_dict(handle)
                return {key: document[key] for key in fields}

        assert native_columns() == all_columns()
        measure("mmCIF SIFTS columns", native_columns, all_columns)
    if args.rhea_crossrefs:
        records = [(row["external_id"], row["master_id"]) for row in data.iter_rhea_cross_references(args.rhea_crossrefs)]
        compare(f"Three-way double cold, {len(records)} pairs", pairs,
                lambda: data.split_double_cold_three_way(records))
    if args.pocket_structure:
        model = io.read_structure(args.pocket_structure)
        sites = pocket.extract_ligand_pockets(model, "HEM")
        if sites:
            batch = lambda: pocket.get_residue_sasa_many(model, sites)
            singles = lambda: [pocket.get_residue_sasa(model, site) for site in sites]
            assert batch() == singles()
            measure(f"{len(sites)} pocket SASA", batch, singles, rounds=3)


if __name__ == "__main__":
    main()
