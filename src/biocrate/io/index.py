"""Byte-offset indexes for uncompressed UTF-8 FASTA and JSON Lines."""

from contextlib import contextmanager
from hashlib import sha256
from os import fstat
from pathlib import Path
from re import compile

from .._native import _C
from .json import _loads, read_json, write_json


def _plain(path):
    if Path(path).suffix.lower() == ".gz":
        raise ValueError("Byte offsets require an uncompressed file")
    return open(path, "rb")


def _file_state(file):
    state = fstat(file.fileno())
    return state.st_size, state.st_mtime_ns, state.st_ctime_ns


_NEWLINE = compile(rb"\r\n|[\r\n]")
_BARE_CR = compile(rb"\r(?!\n)")
_BLOCK_SIZE = 64 * 1024


def _fasta_lines(file, digest=None):
    """Yield (byte offset, line), recognizing LF, CRLF and CR."""
    offset = file.tell()
    parts = []
    trailing_cr = b""
    while chunk := file.read(_BLOCK_SIZE):
        if digest is not None:
            digest.update(chunk)
        chunk = trailing_cr + chunk
        trailing_cr = b"\r" if chunk.endswith(b"\r") else b""
        if trailing_cr:
            chunk = chunk[:-1]
        start = 0
        for ending in _NEWLINE.finditer(chunk):
            parts.append(chunk[start:ending.end()])
            line = b"".join(parts)
            yield offset, line
            offset += len(line)
            parts.clear()
            start = ending.end()
        if start < len(chunk):
            parts.append(chunk[start:])
    if parts or trailing_cr:
        yield offset, b"".join(parts) + trailing_cr


def _scan_fasta(file, digest):
    offsets = {}
    if _C is not None:
        position = file.tell()
        while chunk := file.read(256 * 1024):
            block = chunk
            # Finish only complete physical lines, treating CRLF as one ending.
            if chunk.endswith(b"\r") or not chunk.endswith(b"\n"):
                end = max(chunk.rfind(b"\n"), chunk.rfind(b"\r", 0, len(chunk) - 1)) + 1
                block = chunk[:end]
            if not block:
                file.seek(position)
                break
            rows = _C.fasta_header_offsets(block, bool(offsets))
            if rows is NotImplemented:
                file.seek(position)
                break
            for key, relative in rows:
                if key in offsets:
                    raise ValueError(f"Empty or duplicate FASTA ID at byte {position + relative}")
                offsets[key] = position + relative
            if digest is not None:
                digest.update(block)
            position += len(block)
            if block is not chunk:
                # Small final lines and unusual long lines take the universal line path.
                file.seek(position)
    for position, line in _fasta_lines(file, digest):
        text = line.decode("utf-8").strip()
        if text.startswith(">"):
            fields = text[1:].split()
            if not fields or fields[0] in offsets:
                raise ValueError(f"Empty or duplicate FASTA ID at byte {position}")
            offsets[fields[0]] = position
        elif text and not offsets:
            raise ValueError(f"Sequence before FASTA header at byte {position}")
    return offsets


def _scan(file, format, digest=None):
    if format == "fasta":
        return _scan_fasta(file, digest)
    offsets = []
    position = file.tell()
    for line in file:
        if digest is not None:
            digest.update(line)
        if line.strip(b" \t\r\n"):
            offsets.append(position)
        position += len(line)
    return offsets


def index_fasta(path):
    """Map each primary FASTA ID to its byte offset. Reject duplicate IDs."""
    with _plain(path) as file:
        return _scan(file, "fasta")


def index_jsonl(path):
    """Return byte offsets of nonblank JSONL records."""
    with _plain(path) as file:
        return _scan(file, "jsonl")


def _read_fasta_record(file, offset, key):
    file.seek(offset)
    lines = _fasta_lines(file)
    _, head = next(lines, (offset, b""))
    head = head.decode("utf-8").strip()
    if not head.startswith(">") or head[1:].split()[:1] != [key]:
        raise ValueError("Index does not match FASTA file")
    sequence = []
    for _, line in lines:
        text = line.decode("utf-8").strip()
        if text.startswith(">"):
            break
        sequence.extend(text.split())
    return "".join(sequence)


def read_indexed_fasta(path, index, key):
    """Read one record using an in-memory offset index from an unchanged file."""
    with _plain(path) as file:
        return _read_fasta_record(file, index[key], key)


def read_indexed_jsonl(path, index, row):
    """Read one zero-based record using offsets from an unchanged file."""
    with _plain(path) as file:
        file.seek(index[row])
        return _loads(file.readline())


def write_file_index(path, source, *, format):
    """Save offsets and a source checksum to a JSON index."""
    if format not in ("fasta", "jsonl"):
        raise ValueError("Index format must be fasta or jsonl")
    if Path(path).resolve() == Path(source).resolve() or (
        Path(path).exists() and Path(path).samefile(source)
    ):
        raise ValueError("Index and source must be separate files")
    with _plain(source) as file:
        state = _file_state(file)
        digest = sha256()
        offsets = _scan(file, format, digest)
        if _file_state(file) != state:
            raise ValueError("Source changed while building the index")
    write_json(path, {"version": 2 if format == "fasta" else 1, "format": format, "sha256": digest.hexdigest(),
                      "size": state[0], "offsets": offsets})


class _IndexedFile:
    def __init__(self, file, state, format, offsets):
        self._file = file
        self._state = state
        self._format = format
        self._offsets = offsets

    def __len__(self):
        return len(self._offsets)

    def __getitem__(self, key):
        if _file_state(self._file) != self._state:
            raise ValueError("Source changed after index validation")
        offset = self._offsets[key]
        if self._format == "fasta":
            value = _read_fasta_record(self._file, offset, key)
        else:
            self._file.seek(offset)
            value = _loads(self._file.readline())
        if _file_state(self._file) != self._state:
            raise ValueError("Source changed during indexed read")
        return value


@contextmanager
def open_indexed_file(source, index_path):
    """Verify the source once and provide random access for the life of the handle."""
    index = read_json(index_path)
    if index["version"] not in (1, 2) or index["format"] not in ("fasta", "jsonl"):
        raise ValueError("Unsupported index format or version")
    offsets = index["offsets"]
    expected = dict if index["format"] == "fasta" else list
    if not isinstance(offsets, expected):
        raise ValueError("Invalid index offsets")
    with _plain(source) as file:
        state = _file_state(file)
        if index["size"] != state[0]:
            raise ValueError("Indexed file size changed")
        digest = sha256()
        carry = b""
        legacy_fasta = index["format"] == "fasta" and index["version"] == 1
        for block in iter(lambda: file.read(1024 * 1024), b""):
            digest.update(block)
            if legacy_fasta:
                current = carry + block
                carry = b"\r" if current.endswith(b"\r") else b""
                if _BARE_CR.search(current[:-1] if carry else current):
                    raise ValueError("Rebuild the old FASTA index for CR line endings")
        if carry:
            raise ValueError("Rebuild the old FASTA index for CR line endings")
        if digest.hexdigest() != index["sha256"] or _file_state(file) != state:
            raise ValueError("Indexed file checksum mismatch")
        yield _IndexedFile(file, state, index["format"], offsets)
