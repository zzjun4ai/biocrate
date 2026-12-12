"""Compare full reads and pocket kernels on fixed inputs, with equality checks."""

from argparse import ArgumentParser
from contextlib import contextmanager
from importlib import import_module
from pathlib import Path
import gc
from statistics import median
from tempfile import TemporaryDirectory
from time import perf_counter

import numpy as np

from biocrate import HAS_C, io, pocket, reaction, sequence


@contextmanager
def python_only(name):
    module = import_module("biocrate." + name)
    old = module._C
    module._C = None
    try:
        yield
    finally:
        module._C = old


def snapshot(structure):
    return (structure.header, [(m.id, m.serial_num) for m in structure],
            [(r.resname, r.segid, a.full_id, a.serial_number, a.fullname, a.element, a.occupancy, a.bfactor,
              tuple(a.coord), None if a.anisou_array is None else tuple(a.anisou_array))
             for m in structure for c in m for r in c.get_unpacked_list() for a in r.get_unpacked_list()])


def measure(label, native, python, rounds=7):
    fast, slow = [], []
    for i in range(rounds):
        funcs = [(python, slow), (native, fast)] if i % 2 else [(native, fast), (python, slow)]
        for fn, times in funcs:
            gc.collect()
            start = perf_counter()
            result = fn()
            times.append(perf_counter() - start)
            del result
    print(f"{label}: {1e3 * median(slow):.2f} -> {1e3 * median(fast):.2f} ms ({median(slow)/median(fast):.2f}x)")


def compare_paths(path):
    native, python = lambda: io.read_structure(path), lambda: io.read_structure(path, native=False)
    assert snapshot(native()) == snapshot(python()), path
    measure(str(path), native, python)


def compare_module(label, module, function, *, arrays=False):
    def python():
        with python_only(module):
            return function()
    if arrays:
        np.testing.assert_allclose(function(), python(), atol=1e-13)
    else:
        assert function() == python()
    measure(label, function, python)


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("structures", type=Path, nargs="*", help="Optional PDB/mmCIF files, plain or gzip")
    cli.add_argument("--tsv", type=Path, help="Optional unquoted TSV with a header")
    cli.add_argument("--reaction-smiles", type=Path, help="Optional headerless Rhea reaction SMILES file")
    cli.add_argument("--tmp", type=Path, default=None, help="Directory for temporary benchmark inputs")
    args = cli.parse_args()
    if not HAS_C:
        cli.error("The biocrate C extension is required")
    from biocrate.pocket.geometry import _minimum_distances

    for path in args.structures:
        compare_paths(path)
    rng = np.random.default_rng(514)
    atom_coordinates = rng.uniform(0, 100, (30_000, 3))
    ligand_coordinates = rng.uniform(0, 100, (24, 3))
    compare_module("30k atoms x 24 points", "pocket.geometry", lambda: _minimum_distances(atom_coordinates, ligand_coordinates),
                   arrays=True)
    if args.structures:
        structure = io.read_structure(args.structures[0])
        if pocket.list_ligands(structure):
            def native_pockets():
                return pocket.extract_ligand_pockets(structure, backend="scan")

            def fallback_pockets():
                with python_only("pocket.geometry"):
                    return native_pockets()

            for left, right in zip(native_pockets(), fallback_pockets(), strict=True):
                assert left.residue_ids == right.residue_ids and left.ligand_id == right.ligand_id
                np.testing.assert_allclose([d for _, d in left.contact_distances],
                                           [d for _, d in right.contact_distances], atol=1e-13)
            measure("full ligand pockets", native_pockets, fallback_pockets)
    sequences = ["ACGTRYNV" * 125] * 5_000
    compare_module("5k sequences x 1k bases", "sequence.analysis", lambda: [sequence.sequence_stats(s) for s in sequences])
    with TemporaryDirectory(dir=args.tmp) as tmp:
        for suffix in ("", ".gz"):
            fasta = Path(tmp) / ("seq.fa" + suffix)
            io.write_fasta(fasta, ((str(i), "ACGT" * 250) for i in range(20_000)))
            compare_module(f"20k FASTA records ({suffix or 'plain'})", "io.fasta", lambda: sum(len(s) for _, s in io.iter_fasta(fasta)))
    if args.tsv:
        compare_module("TSV file", "io.tables", lambda: list(io.iter_tsv(args.tsv)))
    if args.reaction_smiles:
        from itertools import islice

        from biocrate.data import iter_rhea_smiles
        from biocrate.reaction.standardization import _batch_reaction_key

        samples = [s for _, s in islice(iter_rhea_smiles(args.reaction_smiles), 0, None, 64)]

        def cached():
            key = _batch_reaction_key()
            return [key(s) for s in samples]

        def uncached():
            return [reaction.reaction_key(s) for s in samples]

        assert cached() == uncached()
        measure(f"Rhea keys ({len(samples)} reactions)", cached, uncached)


if __name__ == "__main__":
    main()
