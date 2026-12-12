import gzip
from io import StringIO
from random import Random

import pytest

from biocrate import io, pocket, sequence
from biocrate._native import _C
from biocrate.data import pairs
from biocrate.io import index, structure
from biocrate.sequence import editing, qc

from test_pockets import G, PDB

pytestmark = pytest.mark.skipif(_C is None, reason="C extension unavailable")


def test_native_fasta_offsets_boundaries_and_digest(tmp_path, monkeypatch):
    source = tmp_path / "records.fa"
    raw = (b">a description\r\n" + b"A" * 263_000 + b"\r\n"
           + b"  >b\rAC\n" + ">β details\rTG".encode("utf-8"))
    source.write_bytes(raw)
    assert _C.fasta_header_offsets(b" >a\r\nA\r>b\nAC", False) == [("a", 0), ("b", 7)]
    once = io.index_fasta(source)
    native = tmp_path / "native.json"
    io.write_file_index(native, source, format="fasta")
    monkeypatch.setattr(index, "_C", None)
    assert io.index_fasta(source) == once
    plain = tmp_path / "plain.json"
    io.write_file_index(plain, source, format="fasta")
    assert io.read_json(native) == io.read_json(plain)
    with io.open_indexed_file(source, native) as rows:
        assert (rows["a"], rows["b"], rows["β"]) == ("A" * 263_000, "AC", "TG")


@pytest.mark.parametrize("options,source", [
    ({}, "abj OUxZ"), ({"remove_gaps": True, "remove_terminal_stop": True}, "a..B\t-\x1fCZ*-- "),
    ({"remove_terminal_stop": True}, "A*B*"), ({}, " A\u00a0C "),
    ({}, "Aß"), ({"molecule_type": "RNA"}, "auN"), ({"molecule_type": "DNA"}, "\r\n"),
    ({"molecule_type": "DNA", "remove_terminal_stop": True}, "AC*"),
])
def test_sequence_offsets_exact_python_parity(monkeypatch, options, source):
    def attempt():
        try:
            return sequence.clean_sequence(source, **options)
        except ValueError as exc:
            return type(exc), str(exc)
    actual = attempt()
    monkeypatch.setattr(editing, "_C", None)
    assert attempt() == actual


@pytest.mark.parametrize("compressed", [False, True])
@pytest.mark.parametrize("last", [
    b"@wrapped\nAC\nTG\n+wrapped\n!I\n?@\n",
    b"@last\r\nAC\r\n+\r\n@@",
    b"@last\nAC\n+\n@\x7f\n",
    b"@last\nAC\n+\n@I\nunrelated\n",
    "@réad\nAC\n+\nII\n".encode("utf-8"),
    b"@last\rAC\r+\rII\r",
])
def test_fastq_native_python_boundary_parity(tmp_path, monkeypatch, compressed, last):
    path = tmp_path / ("records.fq.gz" if compressed else "records.fq")
    body = (b"@repeat full description \r\nATCG\r\n+\r\n@@I!\r\n" * 8_000) + last
    path.write_bytes(gzip.compress(body) if compressed else body)

    def consume():
        rows = []
        try:
            rows.extend(io.iter_fastq(path, full_header=True))
        except ValueError as exc:
            return rows, str(exc)
        return rows, None

    actual = consume()
    assert actual[0][0] == ("repeat full description", "ATCG", "@@I!")
    monkeypatch.setattr(qc, "_C", None)
    assert actual == consume()


CIF = """\
data_demo
_metadata.title
;line one
 second line
;
loop_
_atom_site.id
_atom_site.auth_seq_id
_atom_site.note
1 2 'a # comment'
2 3 "alpha's"
#
loop_
_pdbx_poly_seq_scheme.id
_pdbx_poly_seq_scheme.seq
1 1
2 3
#
_extra.note 'two words'
"""


def test_projected_cif_matches_full_biopython():
    columns = ("_metadata.title", "_atom_site.auth_seq_id", "_pdbx_poly_seq_scheme.")
    for text in (CIF, CIF.replace("line one", "ὕδωρ"), CIF + "loop_\n_y.a\n_y.b\n1\n"):
        all_columns = structure._read_cif_dict(StringIO(text), native=False)
        expected = {k: v for k, v in all_columns.items() if k in columns[:2] or k.startswith(columns[2])}
        assert structure._read_cif_columns(StringIO(text), columns) == expected
    assert _C.cif_columns(CIF, columns) == structure._read_cif_columns(StringIO(CIF), columns)


def test_component_order_and_errors():
    rng = Random(128)
    for size in (0, 1, 50, 5000):
        rows = [(f"e{rng.randrange(300)}", f"r{rng.randrange(300)}") for _ in range(size)]
        assert _C.component_labels(iter(rows)) == pairs._component_labels_python(iter(rows))
    rows = [("E0", "R0"), ("E1", "R1"), ("E0", "R1"), ("E2", "R2")]
    assert _C.component_labels(rows) == [0, 0, 0, 3]
    with pytest.raises(ValueError, match="row 2"):
        pairs.split_double_cold([rows[0], ("", "R1")])


def test_batched_sasa_does_not_mutate_structure(tmp_path, monkeypatch):
    from Bio.PDB.SASA import ShrakeRupley

    path = tmp_path / "source.pdb"
    path.write_text(PDB)
    structure_obj = io.read_structure(path)
    first, second = pocket.extract_ligand_pockets(structure_obj, "LIG", 2)
    expected = [pocket.get_residue_sasa(structure_obj, item) for item in (first, second)]
    compute = ShrakeRupley.compute
    calls = []

    def tracked(self, entity, **options):
        calls.append(entity.id)
        return compute(self, entity, **options)

    monkeypatch.setattr(ShrakeRupley, "compute", tracked)
    assert pocket.get_residue_sasa_many(path, (first, second)) == expected
    assert calls == [0]
    assert not hasattr(structure_obj[0]["A"][G[1]], "sasa")
