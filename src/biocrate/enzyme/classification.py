"""EC syntax and classification. No registry lookup is implied."""

import re
from types import MappingProxyType

EC_CLASS_NAMES = MappingProxyType({
    1: "Oxidoreductases",
    2: "Transferases",
    3: "Hydrolases",
    4: "Lyases",
    5: "Isomerases",
    6: "Ligases",
    7: "Translocases",
})
_EC = re.compile(r"(?:EC\s*:?\s*)?([1-7]\.(?:[1-9][0-9]*|-)\.(?:[1-9][0-9]*|-)\.(?:n?[1-9][0-9]*|-))", re.I)


def normalize_ec_number(value: str) -> str:
    match = _EC.fullmatch(value.strip())
    if not match:
        raise ValueError(f"Invalid EC number: {value!r}")
    number = match[1].lower()
    if re.search(r"-\.[^-]", number):
        raise ValueError("Unknown EC levels must be trailing")
    return number


def is_valid_ec_number(value: str) -> bool:
    if not isinstance(value, str):
        return False
    try:
        normalize_ec_number(value)
    except ValueError:
        return False
    return True


def parse_ec_number(value: str) -> tuple:
    """Numeric levels are integers, missing levels None, preliminary serials 'n...'."""
    return tuple(None if s == "-" else int(s) if s.isdigit() else s
                 for s in normalize_ec_number(value).split("."))


def extract_ec_numbers(text: str) -> list[str]:
    """Distinct EC numbers in text order, allowing a terminal sentence period."""
    pattern = r"(?<![\w.])" + _EC.pattern + r"(?![\w-]|\.\w)"
    return list(dict.fromkeys(m[1].lower() for m in re.finditer(pattern, text, re.I)
                              if is_valid_ec_number(m[1])))


def ec_prefix(value: str, level: int) -> str:
    if type(level) is not int or level not in range(1, 5):
        raise ValueError("level must be 1 to 4")
    return ".".join(normalize_ec_number(value).split(".")[:level])


def ec_class_name(value: str) -> str:
    return EC_CLASS_NAMES[parse_ec_number(value)[0]]


def ec_common_depth(left: str, right: str) -> int:
    for i, (a, b) in enumerate(zip(parse_ec_number(left), parse_ec_number(right))):
        if a is None or a != b:
            return i
    return 4


def ec_distance(left: str, right: str) -> int:
    """Tree edge count between known prefixes, ignoring trailing unknowns."""
    depths = [sum(x is not None for x in parse_ec_number(s)) for s in (left, right)]
    return sum(depths) - 2 * ec_common_depth(left, right)
