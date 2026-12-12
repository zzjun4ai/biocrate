from collections.abc import Iterable, Iterator, Mapping
from io import StringIO, TextIOWrapper
from os import PathLike

from .._native import _C
from .text import _atomic_path, _open


def _fasta(lines, full_header, first_line):
    seq_id = None
    seq_parts = []

    for line_number, line in enumerate(lines, first_line):
        line = line.strip()
        if not line:
            continue

        if line.startswith(">"):
            if seq_id is not None:
                yield seq_id, "".join(seq_parts)

            header = line[1:].strip()
            if not header:
                raise ValueError(f"Empty FASTA header at line {line_number}")

            seq_id = header if full_header else header.split()[0]
            seq_parts = []
        else:
            if seq_id is None:
                raise ValueError(f"Sequence before FASTA header at line {line_number}")
            seq_parts.append("".join(line.split()))

    if seq_id is not None:
        yield seq_id, "".join(seq_parts)


def iter_fasta(path: str | PathLike, *, full_header: bool = False) -> Iterator[tuple[str, str]]:
    """Stream FASTA records in file order, including duplicate IDs."""
    if _C is None:
        with _open(path, "rt") as file:
            yield from _fasta(file, full_header, 1)
        return
    with _open(path, "rb") as file:
        buffered, first_line, offset = b"", 1, 0
        while True:
            chunk = file.read(512 * 1024)
            buffered += chunk
            if chunk:
                split = buffered.rfind(b"\n>")
                if split < 0:
                    # Unusually long record or indented headers. Continue streaming whole lines.
                    file.seek(offset)
                    with TextIOWrapper(file, encoding="utf-8", newline=None) as handle:
                        yield from _fasta(handle, full_header, first_line)
                    return
                complete, buffered = buffered[:split + 1], buffered[split + 1:]
            else:
                complete = buffered
            records = _C.fasta_records(complete, full_header)
            if records is NotImplemented:
                text = StringIO(complete.decode("utf-8"), newline=None)
                yield from _fasta(text, full_header, first_line)
                first_line += text.getvalue().count("\n")
            else:
                yield from records
                first_line += complete.count(b"\n")
            if not chunk:
                return
            offset += len(complete)


def read_fasta(path: str | PathLike, *, full_header: bool = False) -> dict[str, str]:
    """Read FASTA into a dictionary, rejecting duplicate keys."""
    records = {}
    for key, sequence in iter_fasta(path, full_header=full_header):
        if key in records:
            raise ValueError(f"Duplicate FASTA key: {key}")
        records[key] = sequence
    return records


def write_fasta(path: str | PathLike, records: Iterable[tuple[str, str]] | Mapping[str, str]):
    if isinstance(records, Mapping):
        records = records.items()
    with _atomic_path(path) as temp, _open(temp, "wt") as file:
        for uid, seq in records:
            file.write(f">{uid}\n{seq}\n")
