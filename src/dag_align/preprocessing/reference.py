"""Lossless raw GFA inspection and bounded, coordinate-preserving DAG extraction.

Raw inspection accepts arbitrary link orientations/overlaps and retains ancillary
records. The first executable backend supports ACGT, forward +/+ 0M links only.
No edge is removed to eliminate a cycle: unfolding is by nucleotide walk depth.
"""
from __future__ import annotations

from collections import Counter
from dataclasses import asdict, dataclass, field
from pathlib import Path
from functools import cached_property
import json

from dag_align.graph import DNA_ALPHABET, SequenceDAG
from .sequence_io import open_text
from .gfa import write_gfa


@dataclass(frozen=True)
class Link:
    source: str
    source_orientation: str
    target: str
    target_orientation: str
    overlap: str


@dataclass(frozen=True, order=True)
class Position:
    segment: str
    offset: int
    orientation: str = "+"


@dataclass(frozen=True)
class Coordinate:
    segment: str
    offset: int
    orientation: str
    copy: int


@dataclass
class RawReference:
    segments: dict[str, str]
    links: list[Link]
    records: list[tuple[str, ...]] = field(default_factory=list)

    @cached_property
    def forward_links(self) -> set[tuple[str, str]]:
        return {(l.source, l.target) for l in self.links
                if (l.source_orientation, l.target_orientation, l.overlap) == ("+", "+", "0M")}

    def compatibility_issues(self) -> list[str]:
        issues = []
        if any(not s or set(s) - DNA_ALPHABET for s in self.segments.values()):
            issues.append("non_ACGT_or_missing_sequence")
        if any((l.source_orientation, l.target_orientation) != ("+", "+") for l in self.links):
            issues.append("reverse_orientation")
        if any(l.overlap != "0M" for l in self.links):
            issues.append("nonzero_or_unknown_overlap")
        unknown = sorted({r[0] for r in self.records} - {"H", "S", "L", "P"})
        if unknown:
            issues.append("unsupported_records:" + ",".join(unknown))
        return issues

    def require_supported(self) -> None:
        if issues := self.compatibility_issues():
            raise ValueError("Unsupported reference features: " + ", ".join(issues))

    def adjacency(self) -> tuple[dict[str, list[str]], dict[str, list[str]]]:
        successors = {s: [] for s in self.segments}
        predecessors = {s: [] for s in self.segments}
        for link in self.links:
            if link.target not in successors[link.source]:
                successors[link.source].append(link.target)
                predecessors[link.target].append(link.source)
        return successors, predecessors

    def cyclic_components(self) -> list[list[str]]:
        """Iterative Kosaraju on declared segment directions (ignores orientation).

        This is an exact cycle report for the forward backend; for oriented
        graphs the report is only a structural diagnostic, not a walk model.
        """
        successors, predecessors = self.adjacency()
        seen = set()
        finished = []
        for start in self.segments:
            if start in seen:
                continue
            seen.add(start)
            stack = [(start, iter(successors[start]))]
            while stack:
                v, children = stack[-1]
                child = next(children, None)
                if child is None:
                    finished.append(v)
                    stack.pop()
                elif child not in seen:
                    seen.add(child)
                    stack.append((child, iter(successors[child])))
        seen.clear()
        components = []
        for start in reversed(finished):
            if start in seen:
                continue
            seen.add(start)
            stack = [start]
            component = []
            while stack:
                v = stack.pop()
                component.append(v)
                for parent in predecessors[v]:
                    if parent not in seen:
                        seen.add(parent)
                        stack.append(parent)
            if len(component) > 1 or start in successors[start]:
                components.append(sorted(component))
        return components

    def inspect(self) -> dict:
        return {
            "segments": len(self.segments), "links": len(self.links),
            "segment_bases": sum(len(s) for s in self.segments.values()),
            "record_counts": dict(Counter(r[0] for r in self.records)),
            "link_formats": dict(Counter(f"{l.source_orientation}/{l.target_orientation}/{l.overlap}" for l in self.links)),
            "compatibility_issues": self.compatibility_issues(),
            "cyclic_components_declared_direction": self.cyclic_components(),
            "cycle_report_scope": "segment directions; orientations ignored",
            "path_records": "retained as metadata; not used to add graph edges",
        }


def read_raw_gfa(path: str | Path) -> RawReference:
    segments = {}
    links = []
    records = []
    with open_text(path) as handle:
        for lineno, line in enumerate(handle, 1):
            if not line.strip() or line.startswith("#"):
                continue
            fields = tuple(line.rstrip("\r\n").split("\t"))
            records.append(fields)
            if fields[0] == "S":
                if len(fields) < 3 or not fields[1] or fields[1] in segments:
                    raise ValueError(f"GFA line {lineno}: invalid/duplicate segment")
                segments[fields[1]] = fields[2].upper()
            elif fields[0] == "L":
                if len(fields) < 6 or fields[2] not in ("+", "-") or fields[4] not in ("+", "-"):
                    raise ValueError(f"GFA line {lineno}: malformed link")
                links.append(Link(*fields[1:6]))
    if not segments:
        raise ValueError("GFA has no segments")
    if any(l.source not in segments or l.target not in segments for l in links):
        raise ValueError("GFA link refers to missing segment")
    return RawReference(segments, links, records)


class ReferenceTraversal:
    """Reusable nucleotide-position traversal; never reads annotations."""

    def __init__(self, reference: RawReference):
        reference.require_supported()
        self.reference = reference
        self.successors, self.predecessors = reference.adjacency()

    def check(self, p: Position) -> None:
        if p.orientation != "+" or p.segment not in self.reference.segments or not 0 <= p.offset < len(self.reference.segments[p.segment]):
            raise ValueError(f"Invalid/unsupported reference position: {p}")

    def next(self, p: Position) -> list[Position]:
        if p.offset + 1 < len(self.reference.segments[p.segment]):
            return [Position(p.segment, p.offset + 1)]
        return [Position(s, 0) for s in self.successors[p.segment]]

    def previous(self, p: Position) -> list[Position]:
        if p.offset:
            return [Position(p.segment, p.offset - 1)]
        return [Position(s, len(self.reference.segments[s]) - 1) for s in self.predecessors[p.segment]]

    def upstream_starts(self, anchor: Position, flank: int, max_positions: int = 10000) -> list[Position]:
        self.check(anchor)
        if flank < 0:
            raise ValueError("flank must be nonnegative")
        frontier = {anchor}
        terminal = set()
        for _ in range(flank):
            following = set()
            for p in frontier:
                parents = self.previous(p)
                if not parents:
                    terminal.add(p)
                following.update(parents)
            frontier = following
            if len(frontier) + len(terminal) > max_positions:
                raise ValueError("Upstream position budget exceeded")
        return sorted(frontier | terminal)


@dataclass
class DAGRegion:
    graph: SequenceDAG
    coordinates: dict[str, Coordinate]
    metadata: dict

    def recover(self, path: tuple[str, ...]) -> list[dict]:
        return [asdict(self.coordinates[v]) for v in path]

    def validate(self, traversal: ReferenceTraversal) -> None:
        self.graph.topological_order()
        if set(self.coordinates) != set(self.graph.labels):
            raise ValueError("Incomplete coordinate map")
        for v, c in self.coordinates.items():
            p = Position(c.segment, c.offset, c.orientation)
            traversal.check(p)
            if self.graph.labels[v] != traversal.reference.segments[c.segment][c.offset]:
                raise ValueError("Coordinate label mismatch")
            for w in self.graph.successors[v]:
                d = self.coordinates[w]
                if d.copy != c.copy + 1 or Position(d.segment, d.offset, d.orientation) not in traversal.next(p):
                    raise ValueError("Extracted edge is not a reference transition")

    def write(self, directory: str | Path) -> None:
        directory = Path(directory)
        directory.mkdir(parents=True, exist_ok=True)
        write_gfa(self.graph, directory / "graph.gfa")
        (directory / "coordinates.json").write_text(json.dumps({
            "metadata": self.metadata,
            "coordinates": {v: asdict(c) for v, c in self.coordinates.items()},
        }, indent=2) + "\n")


def extract_region(traversal: ReferenceTraversal, starts: list[Position], max_bases: int,
                   max_vertices: int = 50000) -> DAGRegion:
    """Unfold all walks from starts up to max_bases, merging equal layer/position.

    Every projected edge is valid; paths beyond the explicit depth are excluded.
    Vertex-budget overflow fails rather than silently dropping branches.
    """
    if not starts or max_bases < 1 or max_vertices < 1:
        raise ValueError("Nonempty starts and positive region budgets required")
    for p in starts:
        traversal.check(p)
    graph = SequenceDAG()
    coords = {}

    def add(p: Position, layer: int) -> str:
        if graph.vertex_count >= max_vertices:
            raise ValueError("DAG region vertex budget exceeded")
        v = f"r{graph.vertex_count}"
        graph.add_vertex(v, traversal.reference.segments[p.segment][p.offset])
        coords[v] = Coordinate(p.segment, p.offset, p.orientation, layer)
        return v

    frontier = {p: add(p, 0) for p in sorted(set(starts))}
    boundary_edges = 0
    for layer in range(1, max_bases):
        following = {}
        for p, v in frontier.items():
            for q in traversal.next(p):
                if q not in following:
                    following[q] = add(q, layer)
                graph.add_edge(v, following[q])
        frontier = following
        if not frontier:
            break
    for p in frontier:
        boundary_edges += len(traversal.next(p))
    region = DAGRegion(graph, coords, {
        "method": "nucleotide_depth_unrolling", "max_bases": max_bases,
        "max_vertices": max_vertices, "starts": [asdict(p) for p in sorted(set(starts))],
        "excluded_frontier_transitions": boundary_edges,
        "copy_semantics": "zero-based nucleotide depth from extraction starts",
        "optimality_scope": "selected bounded DAG only",
    })
    region.validate(traversal)
    return region
