"""Strict DNA FASTA and conventional four-line FASTQ readers/writers."""
from __future__ import annotations
import gzip
from pathlib import Path
from collections.abc import Iterator, Iterable
from dag_align.models import SequenceRead


def open_text(path: str | Path):
    filename = str(path)
    return gzip.open(filename, "rt", encoding="utf-8") if filename.endswith(".gz") else open(filename, "rt", encoding="utf-8")


def read_fasta(path: str | Path) -> Iterator[SequenceRead]:
    with open_text(path) as handle:
        identifier: str | None = None
        parts: list[str] = []
        for line_no, raw in enumerate(handle, start=1):
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if identifier is not None:
                    yield SequenceRead(identifier, "".join(parts))
                identifier = line[1:].split()[0] if line[1:].strip() else ""
                if not identifier:
                    raise ValueError(f"FASTA line {line_no}: missing read identifier")
                parts = []
            else:
                if identifier is None:
                    raise ValueError("FASTA must begin with a > header")
                parts.append(line)
        if identifier is not None:
            yield SequenceRead(identifier, "".join(parts))


def read_fastq(path: str | Path) -> Iterator[SequenceRead]:
    """Supports four-line FASTQ. Wrapped sequences/qualities are rejected."""
    with open_text(path) as f:
        while header := f.readline():
            if not header.strip():
                continue
            seq, plus, quality = f.readline(), f.readline(), f.readline()
            if not (header.startswith("@") and plus.startswith("+") and seq and quality):
                raise ValueError("Invalid or truncated four-line FASTQ record")
            name = header[1:].strip().split()[0]
            if not name:
                raise ValueError("FASTQ record has empty identifier")
            yield SequenceRead(name, seq.strip(), quality.rstrip("\r\n"))


def read_sequences(path: str | Path) -> list[SequenceRead]:
    low = str(path).lower()
    if low.endswith((".fa", ".fasta", ".fna", ".fa.gz", ".fasta.gz", ".fna.gz")):
        return list(read_fasta(path))
    if low.endswith((".fq", ".fastq", ".fq.gz", ".fastq.gz")):
        return list(read_fastq(path))
    raise ValueError("Unsupported read format; use FASTA/FASTQ (optionally .gz)")


def write_fasta(reads: Iterable[SequenceRead], path: str | Path) -> None:
    with open(path, "w", encoding="utf-8") as handle:
        for read in reads:
            handle.write(f">{read.read_id}\n{read.sequence}\n")
