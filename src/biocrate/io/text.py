import gzip
from contextlib import contextmanager
from os import PathLike, replace
from pathlib import Path
from tempfile import NamedTemporaryFile


GZIP_SUFFIX = ".gz"


def _open(path, mode):
    opener = gzip.open if Path(path).suffix.lower() == GZIP_SUFFIX else open
    if "b" in mode:
        return opener(path, mode)
    return opener(path, mode, encoding="utf-8", newline=None if "r" in mode else "")


@contextmanager
def _atomic_path(path):
    path = Path(path)
    with NamedTemporaryFile(dir=path.parent, suffix=path.suffix, delete=False) as handle:
        temp = Path(handle.name)
    try:
        yield temp
        replace(temp, path)
    finally:
        temp.unlink(missing_ok=True)


def read_text(path: str | PathLike):
    with _open(path, "rt") as file:
        return file.read()


def append_text(path: str | PathLike, content: str):
    with _open(path, "at") as file:
        file.write(content)


def write_text(path: str | PathLike, content: str):
    with _atomic_path(path) as temp, _open(temp, "wt") as file:
        file.write(content)


def iter_lines(path: str | PathLike):
    """Yield lines, retaining all whitespace except the line ending."""
    with _open(path, "rt") as file:
        for line in file:
            yield line.removesuffix("\n")


def read_lines(path: str | PathLike):
    """Read all lines, retaining all whitespace except the line ending."""
    return list(iter_lines(path))


def write_lines(path: str | PathLike, content):
    with _atomic_path(path) as temp, _open(temp, "wt") as file:
        for line in content:
            file.write(line + "\n")
