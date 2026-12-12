"""Run with an optional directory of Rhea exports, or use deterministic samples."""

from argparse import ArgumentParser
from itertools import islice
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from bench_native import compare
from biocrate._native import _C
from biocrate.data import rhea
from biocrate.sequence import analysis, qc


def compare_rows(label, module, rows):
    """Check every item in bounded batches before timing consumption of the entire stream."""
    native, reference = rows(), rows()
    count = 0
    while True:
        batch = list(islice(native, 4096))
        with patch.object(module, "_C", None):
            if batch != list(islice(reference, 4096)):
                raise AssertionError(f"{label} differs in batch starting at row {count}")
        if not batch:
            break
        count += len(batch)
    if not count:
        raise ValueError(f"No rows for {label}")
    compare(f"{label} ({count})", module, lambda: sum(1 for _ in rows()))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, nargs="?", help="rhea-reactions.txt.gz and rhea2uniprot_sprot.tsv")
    directory = parser.parse_args().directory
    if _C is None:
        raise SystemExit("Build biocrate._native._C before benchmarking")
    with TemporaryDirectory() as temp:
        if directory:
            refs = directory / "rhea2uniprot_sprot.tsv"
            equations = [row["equation"] for row in rhea.iter_rhea_reactions(directory / "rhea-reactions.txt.gz")]
        else:
            refs = Path(temp) / "xref.tsv"
            refs.write_text("RHEA_ID\tDIRECTION\tMASTER_ID\tID\n" + "23445\tLR\t23444\tP00338\n" * 100000)
            equations = ["CHEBI:16651 + CHEBI:57540 = CHEBI:15361 + CHEBI:57945 + CHEBI:15378",
                         "2 CHEBI:1 + CHEBI:2 => CHEBI:3", "CHEBI:4 <=> CHEBI:5"] * 10000

        compare_rows("Rhea equations", rhea, lambda: (rhea.parse_rhea_equation(x) for x in equations))
        compare_rows("Rhea TSV", rhea, lambda: rhea.iter_rhea_cross_references(refs))
        protein = "mkti reLsT\tWYNPVQGFAHDC\n" * 20
        compare_rows("Protein cleanup", analysis,
                     lambda: (analysis.normalize_sequence(protein, "protein") for _ in range(40000)))
        reads = Path(temp) / "reads.fq"
        reads.write_text(("@read\n" + "ACGT" * 40 + "\n+\n" + "!09I" * 40 + "\n") * 25000)
        compare("FASTQ stats (25000)", qc, lambda: qc.fastq_stats(reads))
