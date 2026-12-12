"""Compare complete pocket selection over the same loaded model."""

from argparse import ArgumentParser
from statistics import median
from time import perf_counter

import numpy as np

from biocrate import HAS_C, io, pocket


def _verify(left, right):
    for scan, tree in zip(left, right, strict=True):
        assert scan.residue_ids == tree.residue_ids
        np.testing.assert_allclose([d for _, d in scan.contact_distances],
                                   [d for _, d in tree.contact_distances], rtol=1e-12, atol=1e-12)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("structure")
    parser.add_argument("--counts", type=int, nargs="+", default=(1, 32, 128, 512, 1024))
    parser.add_argument("--radius", type=float, default=4.5)
    args = parser.parse_args()
    structure = io.read_structure(args.structure)
    coords = np.asarray([atom.coord for atom in next(iter(structure)).get_atoms()])
    print(f"{args.structure} | {len(coords)} atoms | scan native={HAS_C}")
    rng = np.random.default_rng(517)
    for count in args.counts:
        centers = coords[rng.integers(0, len(coords), size=count)]
        timings = {"scan": [], "kdtree": []}

        def extract(backend):
            return pocket.extract_center_pockets(structure, centers, args.radius, backend=backend)

        _verify(extract("scan"), extract("kdtree"))
        for repeat in range(7):
            for backend in ("scan", "kdtree") if repeat % 2 == 0 else ("kdtree", "scan"):
                start = perf_counter()
                extract(backend)
                timings[backend].append((perf_counter() - start) * 1000)
        scan, tree = (median(timings[name]) for name in ("scan", "kdtree"))
        print(f"{count:5d} centers: scan {scan:8.2f} ms, KD-tree {tree:8.2f} ms, speedup {scan/tree:.2f}x")


if __name__ == "__main__":
    main()
