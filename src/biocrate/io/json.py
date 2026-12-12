"""UTF-8 JSON and JSON Lines with optional native decoding."""

import json
import math
import os
from os import PathLike
from pathlib import Path
from typing import Any

from .._native import _C
from .text import _atomic_path, _open


def _finite_float(token):
    value = float(token)
    if not math.isfinite(value):
        raise ValueError(f"Non-finite JSON number: {token}")
    return value


_decoder = json.JSONDecoder(parse_constant=_finite_float, parse_float=_finite_float)


def _loads(data: bytes):
    if _C is not None:
        value = _C.json_loads(data)
        if value is not NotImplemented:
            return value
    return _decoder.decode(data.decode("utf-8"))


def read_json(path: str | PathLike):
    """Read a UTF-8 JSON document, optionally compressed with gzip."""
    with _open(path, "rb") as file:
        return _loads(file.read())


def write_json(path: str | PathLike, data: Any):
    """Serialize before opening the destination so bad input cannot truncate it."""
    data = json.dumps(data, indent=2, ensure_ascii=False, allow_nan=False).encode("utf-8")
    with _atomic_path(path) as temp, _open(temp, "wb") as file:
        file.write(data + b"\n")


def iter_jsonl(path: str | PathLike):
    """Stream nonblank UTF-8 JSON lines with physical line numbers on errors."""
    with _open(path, "rb") as f:
        for number, line in enumerate(f, 1):
            if line.strip(b" \t\r\n"):
                try:
                    yield _loads(line)
                except ValueError as exc:
                    raise ValueError(f"Invalid JSONL at line {number}: {exc}") from exc


def _json_line(record):
    return json.dumps(record, separators=(",", ":"), ensure_ascii=False, allow_nan=False).encode("utf-8") + b"\n"


def write_jsonl(path: str | PathLike, records):
    """Replace a JSONL file only after successful serialization."""
    with _atomic_path(path) as temp, _open(temp, "wb") as out:
        for record in records:
            out.write(_json_line(record))


def append_jsonl(path: str | PathLike, record):
    """Append exactly one JSON value, even when the value is a list."""
    append_jsonl_many(path, (record,))


def append_jsonl_many(path: str | PathLike, records):
    """Append records using one open stream and one trailing-newline check."""
    lines = map(_json_line, records)
    line = next(lines, None)
    if line is None:
        return
    path = Path(path)
    if path.exists() and path.stat().st_size:
        with _open(path, "rb") as file:
            file.seek(-1, os.SEEK_END)
            if file.read(1) not in (b"", b"\n"):
                line = b"\n" + line
    with _open(path, "ab") as file:
        file.write(line)
        file.writelines(lines)
