"""Streaming delimited tables. IDs, including leading zeroes, remain text."""

import csv
import gzip
from itertools import chain
from pathlib import Path

from .._native import _C
from .text import _atomic_path


def _table(path, mode):
    opener = gzip.open if Path(path).suffix.lower() == ".gz" else open
    return opener(path, mode, encoding="utf-8-sig" if mode == "rt" else "utf-8", newline="")


def _validate_columns(fields):
    if not fields or any(not name.strip() for name in fields) or len(set(fields)) != len(fields):
        raise ValueError("Expected unique, nonempty column names")


def _rows(path, delimiter, columns):
    with _table(path, "rt") as handle:
        header = csv.reader(handle, delimiter=delimiter, strict=True)
        fields = next(header, None)
        _validate_columns(fields)
        fields = tuple(fields)
        if columns is not None:
            columns = tuple(columns)
            _validate_columns(columns)
            indices = tuple(fields.index(name) for name in columns)
        if delimiter != "\t" or _C is None or columns is not None:
            offset = header.line_num
            rows = csv.reader(handle, delimiter=delimiter, strict=True)
            for values in rows:
                if not values:
                    continue
                if len(values) != len(fields):
                    raise ValueError(f"Wrong number of fields at line {offset + rows.line_num}")
                yield (dict(zip(fields, values)) if columns is None
                       else {name: values[i] for name, i in zip(columns, indices)})
            return
        number = header.line_num
        limit = csv.field_size_limit()
        for line in handle:
            row = _C.tsv_row(fields, line, limit)
            if row is not NotImplemented:
                number += 1
                yield row
                continue
            reader = csv.reader(chain((line,), handle), delimiter="\t", strict=True)
            values = next(reader)
            number += reader.line_num
            if values:
                if len(values) != len(fields):
                    raise ValueError(f"Wrong number of fields at line {number}")
                yield dict(zip(fields, values))


def _write(path, records, columns, delimiter, null_value):
    if null_value is not None and not isinstance(null_value, str):
        raise TypeError("null_value must be a string or None")
    fields = list(columns)
    _validate_columns(fields)
    with _atomic_path(path) as temp, _table(temp, "wt") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter=delimiter)
        writer.writeheader()
        for i, row in enumerate(records, 1):
            if len(row) != len(fields) or not all(k in row for k in fields):
                raise ValueError(f"Record {i} does not match table columns")
            if null_value is not None:
                if any(v is not None and str(v) == null_value for v in row.values()):
                    raise ValueError(f"Null marker occurs as a value at record {i}")
                row = {k: null_value if v is None else v for k, v in row.items()}
            writer.writerow(row)


def iter_csv(path, *, columns=None, null_value=None):
    """Yield records in order. Empty fields remain strings unless chosen as the null marker."""
    for row in _rows(path, ",", columns):
        yield row if null_value is None else {k: None if v == null_value else v for k, v in row.items()}


def iter_tsv(path, *, columns=None, null_value=None):
    """Yield records from a tab-delimited file, optionally selecting named columns."""
    if null_value is None:
        yield from _rows(path, "\t", columns)
    else:
        for row in _rows(path, "\t", columns):
            yield {k: None if v == null_value else v for k, v in row.items()}


def write_csv(path, records, *, columns, null_value=None):
    """Replace a CSV file from dictionary records, writing an explicit header."""
    _write(path, records, columns, ",", null_value)


def write_tsv(path, records, *, columns, null_value=None):
    """Replace a TSV file from dictionary records, writing an explicit header."""
    _write(path, records, columns, "\t", null_value)
