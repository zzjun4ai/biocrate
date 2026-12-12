"""Pickle and LMDB for trusted data. LMDB keys are UTF-8 strings or decimal integers."""

import pickle
from collections.abc import Mapping
from pathlib import Path

from .text import _atomic_path, _open


def read_pickle(path):
    with _open(path, "rb") as file:
        return pickle.load(file)


def write_pickle(path, content):
    with _atomic_path(path) as temp, _open(temp, "wb") as file:
        pickle.dump(content, file, protocol=pickle.HIGHEST_PROTOCOL)


def _key(key):
    if type(key) not in (str, int) or key == "":
        raise ValueError("Expected a nonempty string or integer LMDB key")
    return str(key).encode("utf-8")


def write_lmdb(path, content, *, map_size_gib=512):
    """Write a mapping, or a list with zero-based keys, in one transaction."""
    import lmdb

    if not isinstance(content, (Mapping, list)):
        raise TypeError("content must be a mapping or list")
    items = content.items() if isinstance(content, Mapping) else enumerate(content)
    env = lmdb.open(str(path), subdir=False, map_size=int(map_size_gib * 1024**3))
    seen = set()
    try:
        with env.begin(write=True) as txn:
            for key, value in items:
                encoded = _key(key)
                if encoded in seen:
                    raise ValueError(f"Duplicate LMDB key after encoding: {key!r}")
                seen.add(encoded)
                txn.put(encoded, pickle.dumps(value, protocol=pickle.HIGHEST_PROTOCOL))
    finally:
        env.close()


def _read_env(path):
    import lmdb

    if not Path(path).is_file():
        raise FileNotFoundError(path)
    return lmdb.open(str(path), subdir=False, readonly=True, create=False, readahead=False)


def read_lmdb(path, key):
    """Read one value or raise KeyError."""
    return read_lmdb_many(path, (key,))[0]


def read_lmdb_many(path, keys):
    """Fetch keys in one snapshot, preserving request order. Raise KeyError for a missing key."""
    env = _read_env(path)
    try:
        with env.begin() as txn:
            result = []
            for key in keys:
                value = txn.get(_key(key))
                if value is None:
                    raise KeyError(key)
                result.append(pickle.loads(value))
            return result
    finally:
        env.close()


def iter_lmdb_items(path):
    """Stream (text key, value) in bytewise key order."""
    env = _read_env(path)
    try:
        with env.begin() as txn, txn.cursor() as cursor:
            for key, value in cursor:
                yield key.decode("utf-8"), pickle.loads(value)
    finally:
        env.close()


def iter_lmdb(path):
    """Stream only values in bytewise key order."""
    for _, value in iter_lmdb_items(path):
        yield value
