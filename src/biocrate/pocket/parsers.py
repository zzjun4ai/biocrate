"""Read existing binding-site outputs using residue keys from the source model."""

import re
from pathlib import Path

from ..io.structure import read_structure
from ..io.tables import iter_csv
from .extract import _PocketSearch, _center_pocket, extract_residue_pocket
from .pocket import _model, _residue_key, _site


def read_p2rank(path, structure, *, model_id=None):
    """Read a *_predictions.csv file using its residue_ids, not its surface-point IDs."""
    model = _model(structure, model_id)
    by_label = {}
    for residue in model.get_residues():
        chain, (flag, number, code) = key = _residue_key(residue)
        if flag == "W":
            continue
        label = f"{chain.strip()}_{number}{code.strip()}"
        by_label.setdefault(label, []).append(key)
    sites = []
    for row in iter_csv(path):
        values = {k.strip(): v.strip() for k, v in row.items()}
        keys = []
        for label in values["residue_ids"].split():
            matches = by_label.get(label, ())
            if len(matches) != 1:
                # P2Rank outputs do not encode the Bio.PDB hetero flag.
                raise ValueError(f"Unresolved or ambiguous P2Rank residue {label!r}")
            keys.append(matches[0])
        sites.append(_site(model, keys, pocket_id=values["name"],
                           center=tuple(float(values["center_" + axis]) for axis in "xyz"),
                           source="p2rank", score=float(values["score"])))
    return sites


def read_fpocket(path, structure, *, model_id=None):
    """Read pocketN_atm.pdb/cif files from the fpocket output or pockets directory."""
    model = _model(structure, model_id)
    folder = Path(path)
    if (folder / "pockets").is_dir():
        folder = folder / "pockets"
    scores, files = {}, {}
    info = list(folder.parent.glob("*_info.txt"))
    if len(info) == 1:
        text = info[0].read_text(encoding="utf-8")
        for match in re.finditer(r"^Pocket\s+(\d+)\s*:\s*\n\s*Score\s*:\s*([^\s]+)", text, re.M):
            scores[int(match[1])] = float(match[2])
    for candidate in sorted(folder.iterdir()):
        match = re.fullmatch(r"pocket(\d+)_atm\.(pdb|cif|mmcif)", candidate.name)
        if match:
            number = int(match[1])
            current = files.get(number)
            if current is None or current.suffix == ".pdb" and candidate.suffix != ".pdb":
                files[number] = candidate
    if not files:
        raise ValueError(f"No fpocket pocketN_atm files in {folder}")
    # Some older outputs number atom files from zero and the info summary from one.
    offset = int(0 in files and {number + 1 for number in files} == scores.keys())
    sites = []
    for number, candidate in sorted(files.items()):
        residues = list(read_structure(candidate).get_residues())
        keys = [_residue_key(r) for r in residues]
        for r, (chain, rid) in zip(residues, keys):
            if model[chain][rid].resname != r.resname:
                raise ValueError(f"fpocket residue {chain!r}, {rid!r} does not match the source structure")
        sites.append(_site(model, keys, pocket_id=f"pocket{number}", source="fpocket", score=scores.get(number + offset)))
    return sites


def read_pocket_residues(path, structure, *, model_id=None):
    """Read a TSV with chain_id, hetero_flag, residue_number and insertion_code."""
    from ..io.tables import iter_tsv

    keys = ((r["chain_id"] or " ", (r["hetero_flag"] or " ", int(r["residue_number"]), r["insertion_code"] or " "))
            for r in iter_tsv(path))
    return extract_residue_pocket(structure, keys, model_id=model_id)


def read_pocket_centers(path, structure, *, model_id=None):
    """Read a TSV with pocket_id, x, y, z and radius and extract each neighborhood."""
    from ..io.tables import iter_tsv

    model = _model(structure, model_id)
    rows = [(r, float(r["radius"])) for r in iter_tsv(path)]
    search = _PocketSearch(model, backend="auto", points=len(rows), radius=max((r for _, r in rows), default=0))
    return [_center_pocket(model, search, (r["x"], r["y"], r["z"]), radius, pocket_id=r["pocket_id"])
            for r, radius in rows]
