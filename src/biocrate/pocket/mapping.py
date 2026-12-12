"""Map selection keys to observed or reference sequence coordinates."""

from ..protein import map_residues
from .geometry import get_residues
from .pocket import _resolve, _residue_key


def get_missing_residues(structure, site):
    model = _resolve(structure, site)
    return tuple(k for k in site if k[0] not in model or k[1] not in model[k[0]])


def get_residue_names(structure, site):
    return dict(zip(site, (r.resname for r in get_residues(structure, site))))


def _observed(model, chain_ids):
    from Bio.PDB.Polypeptide import is_aa

    return {chain: [_residue_key(r) for r in model[chain] if is_aa(r)] for chain in chain_ids}


def get_residue_indices(structure, site):
    """0-based index among observed amino acids, separately for each chain."""
    model = _resolve(structure, site)
    observed = _observed(model, dict.fromkeys(k[0] for k in site if k[0] in model))
    indices = {key: i for ids in observed.values() for i, key in enumerate(ids)}
    return {k: indices.get(k) for k in site}


def get_residue_segments(structure, site):
    """Return contiguous observed index intervals [start, stop), by chain."""
    result = {}
    for chain in dict.fromkeys(k[0] for k in site):
        result[chain] = []
    indices = get_residue_indices(structure, site)
    for chain, intervals in result.items():
        for i in sorted(i for k, i in indices.items() if k[0] == chain and i is not None):
            if intervals and intervals[-1][1] == i:
                intervals[-1] = (intervals[-1][0], i + 1)
            else:
                intervals.append((i, i + 1))
    return result


def map_to_sequence(structure, site, reference):
    """Map to 0-based reference indices. Multi-chain pockets require a chain-to-sequence mapping."""
    model = _resolve(structure, site)
    chains = dict.fromkeys(k[0] for k in site)
    if isinstance(reference, str):
        if len(chains) != 1:
            raise ValueError("A single reference requires a single-chain pocket")
        reference = {next(iter(chains)): reference}
    maps = {chain: map_residues(model[chain], reference[chain]) for chain in chains}
    return {k: maps[k[0]].get(k[1]) for k in site}


def map_to_uniprot(structure, site, mapping):
    """Use data.read_residue_mapping output. Return (accession, 1-based position) or None."""
    model = _resolve(structure, site)
    residues = get_residues(model, site)
    result = {}
    for key, residue in zip(site, residues):
        author, (_, number, insertion) = _source_key(model, key)[0]
        result[key] = mapping.get((model.serial_num, author, number, insertion.strip())) \
            if _is_amino_acid(residue) else None
    return result


def _is_amino_acid(residue):
    from Bio.PDB.Polypeptide import is_aa

    return is_aa(residue)



def _source_key(model, key):
    chain, residue = key
    origin = model.get_parent().xtra.get("assembly_chains", {}).get(chain)
    if origin is None:
        return key, None
    authors = origin["author_chain_ids"]
    if len(authors) != 1:
        raise ValueError(f"Cannot identify a unique source chain for {chain!r}")
    return (authors[0], residue), origin["label_asym_id"]


def get_residue_numbering(structure, site, numbering):
    """Join pocket residue keys to the matching protein.read_residue_numbering records."""
    from collections import defaultdict

    model = _resolve(structure, site)
    index = defaultdict(list)
    for row in numbering:
        if row["model_serial"] in (None, model.serial_num):
            index[row["residue_key"]].append(row)
    result = {}
    for key in site:
        author_key, label = _source_key(model, key)
        result[key] = tuple(row for row in index[author_key] if label is None or row["label_asym_id"] == label)
    return result
