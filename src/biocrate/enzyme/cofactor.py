"""Common cofactor candidates from Rhea chebiId_name.tsv, snapshot 2026-12-11."""

_GROUPS = {
    "nicotinamide": {"NAD+": 57540, "NADH": 57945, "NADP+": 58349, "NADPH": 57783},
    "flavin": {"FAD": 57692, "FADH2": 58307, "FMN": 58210},
    "nucleotide": {"ATP": 30616, "ADP": 456216, "AMP": 456215, "GTP": 37565, "GDP": 58189},
    "acyl": {"CoA": 57287, "acetyl-CoA": 57288},
    "methyl": {"SAM": 59789, "SAH": 57856},
    "metal": {"Mg2+": 18420, "Zn2+": 29105, "Fe2+": 29033, "Fe3+": 29034, "Mn2+": 29035},
    "vitamin": {"PLP": 597326, "TPP": 58937, "biotin": 57586},
    "heme": {"heme b": 60344},
}
_NAMES = {key: group for group, items in _GROUPS.items() for name, number in items.items()
          for key in (name.upper(), f"CHEBI:{number}")}
_NAMES["CHEBI:15422"] = "nucleotide"  # ATP, uncharged acid form


def classify_cofactor(value: str) -> str | None:
    """Look up an abbreviation or exact ChEBI ID. This does not establish a biochemical role."""
    return _NAMES.get(value.strip().upper().replace("(", "").replace(")", ""))


def is_known_cofactor(value: str) -> bool:
    return classify_cofactor(value) is not None


def identify_cofactors(values) -> list[str]:
    return [value for value in values if is_known_cofactor(value)]
