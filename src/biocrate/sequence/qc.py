"""Streaming read quality and assembly statistics."""

from collections import Counter
from collections.abc import Iterable, Iterator
from io import TextIOWrapper
from itertools import zip_longest
from os import PathLike

from .._native import _C
from ..io.text import _atomic_path, _open

__all__ = ["iter_fastq", "write_fastq", "fastq_stats", "assembly_stats", "iter_paired_fastq", "trim_read", "filter_fastq"]


def _check_read(title, seq, quality):
    if not title.strip() or "\n" in title or "\r" in title:
        raise ValueError("Expected a nonempty single-line FASTQ header")
    if not seq or seq.split() != [seq] or len(seq) != len(quality):
        raise ValueError(f"Invalid sequence or FASTQ length mismatch for {title}")
    if not quality.isascii() or not quality.isprintable() or " " in quality:
        raise ValueError(f"Invalid Phred+33 quality for {title}")


def _iter_fastq_text(handle, full_header):
    from Bio.SeqIO.QualityIO import FastqGeneralIterator

    for title, seq, quality in FastqGeneralIterator(handle):
        _check_read(title, seq, quality)
        yield title if full_header else title.split()[0], seq, quality


def iter_fastq(path: str | PathLike, *, full_header: bool = False) -> Iterator[tuple[str, str, str]]:
    """Yield (ID or full title, sequence, raw Phred+33 quality), including wrapped reads."""
    if _C is None:
        with _open(path, "rt") as handle:
            yield from _iter_fastq_text(handle, full_header)
        return

    with _open(path, "rb") as file:
        pending, position = b"", 0
        while True:
            chunk = file.read(256 * 1024)
            pending += chunk
            records, consumed, supported = _C.fastq_records(pending, full_header, not chunk)
            yield from records
            position += consumed
            if not supported or len(pending) - consumed > 256 * 1024:
                file.seek(position)
                with TextIOWrapper(file, encoding="utf-8", newline=None) as handle:
                    yield from _iter_fastq_text(handle, full_header)
                return
            if not chunk:
                return
            pending = pending[consumed:]


def write_fastq(path: str | PathLike, records: Iterable[tuple[str, str, str]]) -> None:
    """Write a stream of (title, sequence, quality) triples."""
    with _atomic_path(path) as temp, _open(temp, "wt") as handle:
        for title, seq, quality in records:
            _check_read(title, seq, quality)
            handle.write(f"@{title}\n{seq}\n+\n{quality}\n")


def fastq_stats(path: str | PathLike) -> dict:
    """Per-base quality fractions and arithmetic mean Phred score over all reads."""
    reads = bases = total = q20 = q30 = 0
    histogram = Counter()
    for _, seq, quality in iter_fastq(path):
        reads += 1
        bases += len(seq)
        if _C is None:
            histogram.update(quality.encode("ascii"))
        else:
            score, n20, n30 = _C.phred_totals(quality)
            total += score
            q20 += n20
            q30 += n30
    if not reads:
        raise ValueError("No FASTQ reads")
    for q, count in histogram.items():
        total += (q - 33) * count
        q20 += count if q >= 53 else 0
        q30 += count if q >= 63 else 0
    return {
        "reads": reads,
        "bases": bases,
        "mean_length": bases / reads,
        "mean_phred": total / bases,
        "q20_fraction": q20 / bases,
        "q30_fraction": q30 / bases,
    }


def assembly_stats(lengths: Iterable[int]) -> dict[str, int]:
    """Calculate contig counts, lengths and N50/L50 without storing sequences."""
    sizes = Counter()
    for n in lengths:
        if not isinstance(n, int) or isinstance(n, bool) or n <= 0:
            raise ValueError("Expected positive integer contig lengths")
        sizes[n] += 1
    if not sizes:
        raise ValueError("Expected positive integer contig lengths")
    total = sum(size * count for size, count in sizes.items())
    remaining = (total + 1) // 2
    used = 0
    for size in sorted(sizes, reverse=True):
        if size * sizes[size] >= remaining:
            return {"contigs": sum(sizes.values()), "total_length": total, "longest": max(sizes),
                    "n50": size, "l50": used + (remaining + size - 1) // size}
        remaining -= size * sizes[size]
        used += sizes[size]



def iter_paired_fastq(left, right):
    """Yield paired FASTQ triples, requiring matching names and record counts."""
    for i, (a, b) in enumerate(zip_longest(iter_fastq(left), iter_fastq(right)), 1):
        if a is None or b is None or a[0].removesuffix("/1") != b[0].removesuffix("/2"):
            raise ValueError(f"Read pair mismatch at record {i}")
        yield a, b


def trim_read(record, *, min_phred=20):
    """Trim ends scoring below a Phred threshold. Return an empty read if all bases fail."""
    name, seq, quality = record
    _check_read(name, seq, quality)
    if not 0 <= min_phred <= 93:
        raise ValueError("min_phred must be between 0 and 93")
    start, stop = 0, len(quality)
    while start < stop and ord(quality[start]) - 33 < min_phred:
        start += 1
    while start < stop and ord(quality[stop - 1]) - 33 < min_phred:
        stop -= 1
    return name, seq[start:stop], quality[start:stop]


def filter_fastq(source, destination, *, min_length=1, max_n_fraction=1.0, min_phred=None):
    """Write retained reads and return counts. For paired reads, use iter_paired_fastq."""
    if min_length < 1 or not 0 <= max_n_fraction <= 1:
        raise ValueError("Invalid length or N fraction")
    counts = dict(kept=0, too_short=0, too_many_n=0)

    def records():
        for read in iter_fastq(source, full_header=True):
            if min_phred is not None:
                read = trim_read(read, min_phred=min_phred)
            seq = read[1]
            if len(seq) < min_length:
                counts["too_short"] += 1
            elif seq.upper().count("N") / len(seq) > max_n_fraction:
                counts["too_many_n"] += 1
            else:
                counts["kept"] += 1
                yield read

    write_fastq(destination, records())
    return counts
