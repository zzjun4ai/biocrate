"""Run after installing biocrate with its optional native extension."""

import json
import random
from pathlib import Path
from statistics import median
from tempfile import TemporaryDirectory
from time import perf_counter
from unittest.mock import patch

from biocrate._native import _C
from biocrate.io import json as json_io
from biocrate.reaction import smiles
from biocrate.sequence import nucleotide


def compare(label, module, run):
    with patch.object(module, "_C", None):
        expected = run()
    if run() != expected:
        raise AssertionError(f"{label} results differ")
    del expected
    times = {None: [], _C: []}
    for i in range(7):
        for backend in (None, _C) if i % 2 == 0 else (_C, None):
            with patch.object(module, "_C", backend):
                start = perf_counter()
                run()
                times[backend].append((perf_counter() - start) * 1000)
    python, native = median(times[None]), median(times[_C])
    print(f"{label}: Python {python:.2f} ms, _C {native:.2f} ms, {python/native:.2f}x")


if __name__ == "__main__":
    if _C is None:
        raise SystemExit("Build biocrate._native._C before benchmarking")
    with TemporaryDirectory() as tmp:
        doc, lines = Path(tmp) / "data.json", Path(tmp) / "data.jsonl"
        rows = [json.dumps({"id": i, "sequence": "ACGT" * 15, "score": i / 50000},
                           separators=(",", ":")) for i in range(50000)]
        doc.write_bytes(("[" + ",".join(rows) + "]").encode())
        lines.write_bytes("\n".join(rows).encode())
        compare("JSON", json_io, lambda: json_io.read_json(doc))
        compare("JSONL", json_io, lambda: list(json_io.iter_jsonl(lines)))
        reactions = ["CC(=O)O.CCO>>CC(=O)OCC.O", "[CH3:1][OH:2]>>[CH2:1]=[O:2]", "CCO>O>CC=O"] * 20000
        compare("split 60k reactions", smiles, lambda: [smiles.split_reaction(s) for s in reactions])
        dna = "".join(random.Random(42).choices("ACGT", k=500000))
        compare("canonical 6-mers", nucleotide, lambda: nucleotide.count_kmers(dna, 6, canonical=True))
