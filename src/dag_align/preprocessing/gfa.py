"""Documented GFA1 subset: S segments, forward +/+ L links with 0M overlap.

Segments may contain multiple bases; they are expanded into one-base vertices.
Other orientations, overlaps, and '*' sequences fail explicitly. We do NOT
pretend to support arbitrary complex genome-graph semantics.
"""
from __future__ import annotations
from pathlib import Path
from dag_align.graph import SequenceDAG, DNA_ALPHABET
from .sequence_io import open_text


def read_gfa(path: str | Path) -> SequenceDAG:
    segments: dict[str, str] = {}
    links: list[tuple[str, str]] = []
    with open_text(path) as fh:
        for lineno, raw in enumerate(fh, start=1):
            line = raw.rstrip("\r\n")
            if not line or line.startswith("#"):
                continue
            fields = line.split("\t")
            record = fields[0]
            if record == "S":
                if len(fields) < 3:
                    raise ValueError(f"GFA line {lineno}: malformed S record")
                ident, sequence = fields[1], fields[2].upper()
                if ident in segments or not ident or any(c not in DNA_ALPHABET for c in sequence) or not sequence:
                    raise ValueError(f"GFA line {lineno}: invalid/duplicate sequence segment")
                segments[ident] = sequence
            elif record == "L":
                if len(fields) < 6:
                    raise ValueError(f"GFA line {lineno}: malformed L record")
                if fields[2] != "+" or fields[4] != "+" or fields[5] != "0M":
                    raise ValueError(f"GFA line {lineno}: only +/+ 0M links are supported")
                links.append((fields[1], fields[3]))
            elif record in ("H",):
                continue
            else:
                raise ValueError(f"GFA line {lineno}: unsupported record {record!r}; only H/S/L supported")
    if not segments:
        raise ValueError("GFA has no S segments")
    graph = SequenceDAG()
    endpoints: dict[str, tuple[str, str]] = {}
    for ident, seq in segments.items():
        ids = [ident] if len(seq) == 1 else [f"{ident}::base::{j}" for j in range(len(seq))]
        for v, base in zip(ids, seq):
            graph.add_vertex(v, base)
        for src, dst in zip(ids, ids[1:]):
            graph.add_edge(src, dst)
        endpoints[ident] = (ids[0], ids[-1])
    for from_seg, to_seg in links:
        if from_seg not in endpoints or to_seg not in endpoints:
            raise ValueError(f"GFA L link refers to missing segment: {from_seg}->{to_seg}")
        graph.add_edge(endpoints[from_seg][1], endpoints[to_seg][0])
    graph.topological_order()
    return graph


def write_gfa(graph: SequenceDAG, path: str | Path) -> None:
    graph.topological_order()
    with open(path, "w", encoding="utf-8") as f:
        f.write("H\tVN:Z:1.0\n")
        for v, base in graph.labels.items():
            # Node IDs must not include tabs/newlines; synthetic IDs are safe.
            if any(c in v for c in "\t\n\r"):
                raise ValueError("Invalid GFA identifier")
            f.write(f"S\t{v}\t{base}\n")
        for src, targets in graph.successors.items():
            for dst in targets:
                f.write(f"L\t{src}\t+\t{dst}\t+\t0M\n")
