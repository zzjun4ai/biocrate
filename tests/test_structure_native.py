import gzip

import numpy as np
import pytest

from biocrate import io, pocket
from biocrate._native import _C
from biocrate.io.structure import _read_cif_dict

from test_pockets import PDB


def _snapshot(structure):
    return (structure.header, [(m.id, m.serial_num) for m in structure],
            [(r.resname, r.segid, a.full_id, a.serial_number, a.fullname, a.element, a.occupancy, a.bfactor,
              tuple(a.coord), None if a.anisou_array is None else tuple(a.anisou_array))
             for m in structure for c in m for r in c.get_unpacked_list() for a in r.get_unpacked_list()])


@pytest.mark.parametrize("extension", [".pdb", ".pdb.gz", ".cif", ".mmcif.gz"])
@pytest.mark.parametrize("models", [False, True])
def test_structure_native_parity(tmp_path, extension, models):
    original = tmp_path / "source.pdb"
    lines = PDB.removesuffix("END\n")
    body = "HEADER    TEST STRUCTURE\n"
    body += ("MODEL        3\n" + lines + "ENDMDL\nMODEL       10\n" + lines + "ENDMDL\n"
             if models else lines)
    original.write_text(body + "END   \n")
    suffix = tmp_path / ("sample" + extension)
    if extension.startswith(".pdb"):
        suffix.write_bytes(gzip.compress(original.read_bytes()) if extension.endswith(".gz") else original.read_bytes())
    else:
        io.write_structure(suffix, io.read_structure(original, native=False))
    slow = io.read_structure(suffix, native=False)
    fast = io.read_structure(suffix, native=True)
    assert fast.id == slow.id == "sample"
    assert _snapshot(fast) == _snapshot(slow)
    np.testing.assert_array_equal(next(fast.get_atoms()).coord, next(slow.get_atoms()).coord)
    if models:
        assert pocket.extract_ligand_pockets(fast, "LIG", 1, model_id=1)[0].model_id == 1


@pytest.mark.skipif(_C is None, reason="native extension unavailable")
def test_native_cif_token_parity():
    from io import StringIO

    text = """data_example
_note.title
;leading
   first line
second line
;
loop_
_a.first
_a.second
'foo#bar' "5' AAA" # comments
'quoted with a '' in it'  A#B
"""
    assert _C.cif_tokens(text) is not NotImplemented
    assert _read_cif_dict(StringIO(text)) == _read_cif_dict(StringIO(text), native=False)
    unicode_text = text.replace("first line", "\u03b1 line")
    assert _C.cif_tokens(unicode_text) is NotImplemented
    assert _read_cif_dict(StringIO(unicode_text)) == _read_cif_dict(StringIO(unicode_text), native=False)


@pytest.mark.skipif(_C is None, reason="native extension unavailable")
def test_native_pdb_fallback_records(tmp_path):
    target = tmp_path / "anisou.pdb"
    line, *_ = PDB.splitlines()
    u = "ANISOU" + line[6:28] + "".join(f"{i:7d}" for i in (100, 200, 300, 400, 500, 600)) + "       C\n"
    target.write_text(line + "\n" + u + "END   \n")
    assert _C.pdb_atoms([line]) is not NotImplemented
    assert _C.pdb_atoms(target.read_text().splitlines(True)) is NotImplemented
    actual = io.read_structure(target)
    assert _snapshot(actual) == _snapshot(io.read_structure(target, native=False))
    assert next(actual.get_atoms()).get_anisou()[0] == pytest.approx(0.01)


@pytest.mark.skipif(_C is None, reason="native extension unavailable")
def test_spatial_c_parity(monkeypatch):
    from biocrate.pocket import geometry

    rng = np.random.default_rng(977)
    left, right = rng.random((71, 3)), rng.random((17, 3))
    parsed = geometry._minimum_distances(left, right)
    monkeypatch.setattr(geometry, "_C", None)
    np.testing.assert_allclose(geometry._minimum_distances(left, right), parsed, atol=1e-13)
