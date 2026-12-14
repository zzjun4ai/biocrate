"""Single-substrate kinetics. Concentrations must use matching units."""

from math import isfinite
from types import MappingProxyType

SECONDS_PER_RATE_UNIT = MappingProxyType({"s^-1": 1, "min^-1": 60, "h^-1": 3600})
MOLAR_PER_CONCENTRATION_UNIT = MappingProxyType({"M": 1, "mM": 1e-3, "uM": 1e-6, "nM": 1e-9, "pM": 1e-12})


def _check(value, *, positive=False):
    if not isfinite(value) or value < 0 or (positive and not value):
        raise ValueError("Expected a finite " + ("positive" if positive else "nonnegative") + " value")
    return value


def convert_kcat(value: float, unit: str, to_unit: str = "s^-1") -> float:
    """Convert turnover rates between inverse seconds, minutes and hours."""
    try:
        return _check(value) * SECONDS_PER_RATE_UNIT[to_unit] / SECONDS_PER_RATE_UNIT[unit]
    except KeyError as exc:
        raise ValueError(f"Unknown rate unit: {exc}") from exc


def convert_concentration(value: float, unit: str, to_unit: str = "M") -> float:
    """Convert Km, Ki or substrate concentrations between molar units."""
    def scale(name):
        return MOLAR_PER_CONCENTRATION_UNIT[name.replace("µ", "u").replace("μ", "u")]

    try:
        return _check(value) * scale(unit) / scale(to_unit)
    except KeyError as exc:
        raise ValueError(f"Unknown concentration unit: {exc}") from exc


def catalytic_efficiency(kcat: float, km: float) -> float:
    return _check(kcat) / _check(km, positive=True)


def turnover_number(vmax: float, enzyme_concentration: float) -> float:
    return _check(vmax) / _check(enzyme_concentration, positive=True)


def michaelis_menten_rate(substrate: float, km: float, vmax: float) -> float:
    return _check(vmax) * _check(substrate) / (_check(km, positive=True) + substrate)



def normalize_kinetic_measurement(record):
    """Normalize kcat, Km or Ki values with units, retaining raw fields and qualifiers."""
    import re

    parameter = record["parameter"]
    value = str(record["value"]).strip()
    number = r"(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?"
    match = re.fullmatch(rf"([<>]=?|[~=≤≥])?\s*({number})(?:\s*(?:–|-)\s*({number}))?", value)
    if not match or (match[1] and match[3]):
        raise ValueError(f"Invalid kinetic measurement: {value!r}")
    if parameter == "kcat":
        convert, unit = convert_kcat, "s^-1"
    elif parameter in ("Km", "Ki"):
        convert, unit = convert_concentration, "M"
    else:
        raise ValueError(f"Unsupported kinetic parameter: {parameter!r}")
    a = convert(float(match[2]), record["unit"])
    b = convert(float(match[3]), record["unit"]) if match[3] is not None else None
    if b is not None and b < a:
        raise ValueError("Kinetic range ends before it starts")
    return {**record, "normalized_value": a if b is None else (a, b), "normalized_unit": unit,
            "qualifier": "range" if b is not None else match[1] or "="}
