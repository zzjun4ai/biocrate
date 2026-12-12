"""Join diagnostics and simple row batches."""

from collections import Counter
from itertools import islice


def audit_join(left, right, *, left_key, right_key=None):
    """Report 0-based unmatched rows, duplicate key counts and matched cardinality."""
    def index(rows, key):
        groups, missing = {}, []
        for i, row in enumerate(rows):
            value = row.get(key)
            if value is None or value == "":
                missing.append(i)
            else:
                groups.setdefault(value, []).append(i)
        return groups, missing

    a, left_missing = index(left, left_key)
    b, right_missing = index(right, left_key if right_key is None else right_key)
    shared = a.keys() & b.keys()
    return {
        "left_missing": left_missing, "right_missing": right_missing,
        "left_unmatched": sorted(i for key in a.keys() - b.keys() for i in a[key]),
        "right_unmatched": sorted(i for key in b.keys() - a.keys() for i in b[key]),
        "left_duplicates": {key: len(rows) for key, rows in a.items() if len(rows) > 1},
        "right_duplicates": {key: len(rows) for key, rows in b.items() if len(rows) > 1},
        "many_to_many": [key for key in a if key in shared and len(a[key]) > 1 and len(b[key]) > 1],
        "matched_left_rows": sum(len(a[key]) for key in shared),
        "matched_right_rows": sum(len(b[key]) for key in shared),
        "joined_rows": sum(len(a[key]) * len(b[key]) for key in shared),
    }


def iter_batches(records, size):
    """Yield lists of at most size input records."""
    if type(size) is not int or size <= 0:
        raise ValueError("Expected a positive batch size")
    records = iter(records)
    while (batch := list(islice(records, size))):
        yield batch


def profile_table(records, *, columns):
    """Count rows, nulls (None or empty string) and distinct non-null values."""
    values = {k: Counter() for k in columns}
    nulls = dict.fromkeys(values, 0)
    count = 0
    for row in records:
        count += 1
        for key, seen in values.items():
            value = row.get(key)
            if value is None or value == "":
                nulls[key] += 1
            else:
                seen[value] += 1
    return {"rows": count, "columns": {
        key: {"nulls": nulls[key], "distinct": len(seen), "unique_rows": sum(n == 1 for n in seen.values())}
        for key, seen in values.items()
    }}



def write_jsonl_shards(directory, records, *, size):
    """Publish a complete batch and its manifest in one directory rename."""
    from pathlib import Path
    from tempfile import TemporaryDirectory

    from ..io import file_sha256, write_json, write_jsonl

    directory = Path(directory)
    directory.parent.mkdir(parents=True, exist_ok=True)
    if directory.exists() and any(directory.iterdir()):
        raise ValueError("Shards require an empty or new directory")
    shards = []
    with TemporaryDirectory(dir=directory.parent, prefix=".shards-") as temporary:
        staging = Path(temporary) / "publish"
        staging.mkdir()
        for number, batch in enumerate(iter_batches(records, size), 1):
            path = staging / f"{number:06d}.jsonl"
            write_jsonl(path, batch)
            shards.append({"file": path.name, "records": len(batch), "sha256": file_sha256(path)})
        write_json(staging / "manifest.json",
                   {"version": 1, "records": sum(shard["records"] for shard in shards), "shards": shards})
        if directory.exists():
            # Windows requires the destination to be absent. rmdir fails if another writer published.
            directory.rmdir()
        staging.rename(directory)
    return [directory / shard["file"] for shard in shards]


def read_shard_manifest(directory):
    """Verify the complete published batch and return its ordered shard manifest."""
    from pathlib import Path

    from ..io import file_sha256, read_json

    directory = Path(directory)
    manifest = read_json(directory / "manifest.json")
    if manifest["version"] != 1:
        raise ValueError("Unsupported shard manifest version")
    total = 0
    for i, shard in enumerate(manifest["shards"], 1):
        name = f"{i:06d}.jsonl"
        if shard["file"] != name or file_sha256(directory / name) != shard["sha256"]:
            raise ValueError(f"Shard verification failed: {name}")
        total += shard["records"]
    if total != manifest["records"]:
        raise ValueError("Shard record totals disagree")
    return manifest
