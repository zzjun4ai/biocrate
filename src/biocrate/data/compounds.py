"""ChEBI and PubChem compound records."""

from ._http import get, numeric_id


def fetch_chebi_compound(chebi_id) -> dict:
    number = numeric_id(chebi_id, "CHEBI")
    return get(f"https://www.ebi.ac.uk/chebi/backend/api/public/compound/{number}/").json()


def fetch_chebi_smiles(chebi_id) -> str | None:
    return (fetch_chebi_compound(chebi_id).get("default_structure") or {}).get("smiles")


def fetch_pubchem_compound(cid) -> dict:
    number = numeric_id(cid, "CID")
    return get(f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{number}/"
               "property/IUPACName,InChIKey,SMILES,MolecularFormula/JSON").json()["PropertyTable"]["Properties"][0]


def fetch_iupac_name(smiles: str) -> str | None:
    records = get("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/smiles/property/IUPACName/JSON",
                  smiles=smiles).json()["PropertyTable"]["Properties"]
    return records[0].get("IUPACName") if records else None
