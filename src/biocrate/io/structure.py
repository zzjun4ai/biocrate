from io import StringIO
from pathlib import Path
from warnings import catch_warnings, simplefilter

from .._native import _C
from .paths import file_sha256
from .text import GZIP_SUFFIX, _open

STRUCTURE_SUFFIXES = frozenset({".pdb", ".cif", ".mmcif"})


def _structure_format(path):
    path = Path(path)
    ext = (path.with_suffix("") if path.suffix.lower() == GZIP_SUFFIX else path).suffix.lower()
    if ext not in STRUCTURE_SUFFIXES:
        raise ValueError(f"Unsupported structure format: {ext}")
    return ext


def _read_cif_dict(handle, native=True):
    from Bio.PDB.MMCIF2Dict import MMCIF2Dict

    if not native or _C is None:
        return MMCIF2Dict(handle)
    text = handle.read()
    tokens = _C.cif_tokens(text)
    if tokens is NotImplemented:
        return MMCIF2Dict(StringIO(text))

    # Use Biopython's interpretation of keys, values and loops.
    class TokenizedCif(MMCIF2Dict):
        def _tokenize(self, handle):
            return iter(tokens)

    return TokenizedCif(StringIO(text))


def _read_cif_columns(handle, columns):
    if _C is not None:
        text = handle.read()
        projected = _C.cif_columns(text, columns)
        if projected is not NotImplemented:
            return projected
        handle = StringIO(text)
    data = _read_cif_dict(handle, native=False)
    names = frozenset(name for name in columns if not name.endswith("."))
    prefixes = tuple(name for name in columns if name.endswith("."))
    return {key: value for key, value in data.items() if key in names or key.startswith(prefixes)}


def _read_pdb_native(lines, structure_id):
    from Bio.PDB import parse_pdb_header
    from Bio.PDB.PDBExceptions import PDBConstructionException, PDBConstructionWarning
    from ._builder import StructureReader
    import numpy as np

    decoded = _C.pdb_atoms(lines)
    if decoded is NotImplemented:
        return None
    records, xyz = decoded
    builder = StructureReader()
    builder.init_structure(structure_id)
    builder.set_header(parse_pdb_header(StringIO("".join(lines[:records[0][0]]))))
    coordinates = np.frombuffer(xyz, dtype="f").reshape(-1, 3)
    chain = seg = residue = model_id = None
    with catch_warnings():
        simplefilter("ignore", PDBConstructionWarning)
        try:
            for row, coord in zip(records, coordinates):
                i, mid, model_serial, atom, fullname, alt, res, ch, ins, num, sg, serial, flag, occ, b, elem = row
                if model_id != mid:
                    builder.init_model(mid, model_serial)
                    model_id, chain, residue = mid, None, None
                builder.set_line_counter(i + 1)
                if seg != sg:
                    builder.init_seg(sg)
                    seg = sg
                if chain != ch:
                    builder.init_chain(ch)
                    chain, residue = ch, None
                key = flag, num, ins, res
                if residue != key:
                    builder.init_residue(res, flag, num, ins)
                    residue = key
                builder.init_atom(atom, coord, b, occ, alt, fullname, serial, elem.upper())
        except PDBConstructionException:
            return None
    return builder.get_structure()


def _read_structure(path, ext, *, structure_id=None, native=True):
    from Bio.PDB import MMCIFParser, PDBParser

    from ..protein._roles import annotate_cif, annotate_pdb
    from ._builder import StructureReader

    if structure_id is None:
        name = Path(path)
        if name.suffix.lower() == GZIP_SUFFIX:
            name = name.with_suffix("")
        structure_id = name.stem
    with _open(path, "rt") as handle:
        if ext == ".pdb":
            lines = handle.readlines()
            structure = _read_pdb_native(lines, structure_id) if native and _C is not None else None
            if structure is None:
                parser = PDBParser(QUIET=True, structure_builder=StructureReader())
                structure = parser.get_structure(structure_id, StringIO("".join(lines)))
            annotate_pdb(structure, lines)
            return structure

        parser = MMCIFParser(QUIET=True, structure_builder=StructureReader())
        if not native or _C is None or not hasattr(parser, "_get_header"):
            structure = parser.get_structure(structure_id, handle)
        else:
            from Bio.PDB.PDBExceptions import PDBConstructionWarning

            # Same builder, numbering and header metadata as MMCIFParser.get_structure.
            parser._mmcif_dict = _read_cif_dict(handle)
            with catch_warnings():
                simplefilter("ignore", PDBConstructionWarning)
                parser._build_structure(structure_id)
                parser._structure_builder.set_header(parser._get_header())
            structure = parser._structure_builder.get_structure()
        annotate_cif(structure, parser._mmcif_dict)
        return structure


def _source_state(path):
    state = Path(path).stat()
    return state.st_dev, state.st_ino, state.st_size, state.st_mtime_ns, state.st_ctime_ns


def read_structure(path, *, structure_id=None, native=True):
    """Read a Bio.PDB Structure and identify its source bytes by SHA-256."""
    state = _source_state(path)
    structure = _read_structure(path, _structure_format(path), structure_id=structure_id, native=native)
    structure.xtra["source_sha256"] = file_sha256(path)
    if _source_state(path) != state:
        raise ValueError("Structure source changed during read")
    return structure


def _write_structure(structure, path, ext):
    from Bio.PDB import PDBIO
    from ._entities import EntityWriter, write_role_remarks
    from .text import _atomic_path

    writer = PDBIO() if ext == ".pdb" else EntityWriter()
    writer.set_structure(structure)
    if ext == ".pdb":
        serials = [model.serial_num for model in writer.structure]
        if len(serials) > 1 or any(serial != 0 for serial in serials):
            if any(not -999 <= serial <= 9999 for serial in serials):
                raise ValueError("PDB model serial exceeds four columns. Use mmCIF.")
            writer.use_model_flag = 1
    with _atomic_path(path) as temporary:
        with _open(temporary, "wt") as handle:
            if ext == ".pdb":
                write_role_remarks(writer.structure, handle)
            writer.save(handle)


def write_structure(path, structure):
    _write_structure(structure, path, _structure_format(path))
