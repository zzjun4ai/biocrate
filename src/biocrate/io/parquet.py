"""Optional Parquet I/O, preserving pandas column types."""

from .text import _atomic_path


def read_parquet(path, *, columns=None):
    """Read a pandas DataFrame, optionally projecting named columns. Requires PyArrow."""
    import pandas as pd

    return pd.read_parquet(path, engine="pyarrow", columns=columns)


def write_parquet(path, table):
    """Atomically write a pandas DataFrame as one Parquet file."""
    with _atomic_path(path) as temp:
        table.to_parquet(temp, engine="pyarrow")
