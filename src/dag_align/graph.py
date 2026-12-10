"""Single-base DAG representation, validation, and path utilities."""
from __future__ import annotations

from collections import deque
from dataclasses import dataclass, field
from typing import Iterator

DNA_ALPHABET = frozenset("ACGT")


@dataclass
class SequenceDAG:
    """A directed acyclic graph of nucleotide-labelled vertices.

    Vertex IDs are stable strings, labels are single A/C/G/T characters.
    Sources/sinks are vertices with no incoming/outgoing edges respectively.
    An empty graph is rejected because the project aligns to nonempty paths.
    """
    labels: dict[str, str] = field(default_factory=dict)
    successors: dict[str, list[str]] = field(default_factory=dict)
    predecessors: dict[str, list[str]] = field(default_factory=dict)

    def add_vertex(self, identifier: str, base: str) -> None:
        if not identifier or identifier in self.labels:
            raise ValueError(f"Invalid or duplicate vertex ID: {identifier!r}")
        base = base.upper()
        if base not in DNA_ALPHABET:
            raise ValueError(f"Vertex {identifier!r} must contain one A/C/G/T base")
        self.labels[identifier] = base
        self.successors[identifier] = []
        self.predecessors[identifier] = []

    def add_edge(self, source: str, target: str) -> None:
        if source not in self.labels or target not in self.labels:
            raise ValueError(f"Unknown vertex in edge {source!r} -> {target!r}")
        if target not in self.successors[source]:
            self.successors[source].append(target)
            self.predecessors[target].append(source)

    @property
    def vertex_count(self) -> int:
        return len(self.labels)

    @property
    def edge_count(self) -> int:
        return sum(map(len, self.successors.values()))

    @property
    def sources(self) -> tuple[str, ...]:
        return tuple(v for v in self.labels if not self.predecessors[v])

    @property
    def sinks(self) -> tuple[str, ...]:
        return tuple(v for v in self.labels if not self.successors[v])

    def topological_order(self) -> tuple[str, ...]:
        if not self.labels:
            raise ValueError("Reference graph cannot be empty")
        indegree = {v: len(self.predecessors[v]) for v in self.labels}
        ready = deque(v for v in self.labels if indegree[v] == 0)
        order: list[str] = []
        while ready:
            v = ready.popleft()
            order.append(v)
            for nxt in self.successors[v]:
                indegree[nxt] -= 1
                if indegree[nxt] == 0:
                    ready.append(nxt)
        if len(order) != len(self.labels):
            raise ValueError("Reference graph has a directed cycle (DAG required)")
        return tuple(order)

    def validate_path(self, path: tuple[str, ...] | list[str], *, local: bool = False) -> bool:
        if not path:
            return local
        if not local and (path[0] not in self.sources or path[-1] not in self.sinks):
            return False
        if any(v not in self.labels for v in path):
            return False
        return all(b in self.successors[a] for a, b in zip(path, path[1:]))

    def spell(self, path: tuple[str, ...] | list[str]) -> str:
        return "".join(self.labels[v] for v in path)

    def induced_subgraph(self, chosen_vertices: set[str], chosen_edges: set[tuple[str, str]] | None = None) -> "SequenceDAG":
        """Return a selected subgraph. Caller must ensure a full source-to-sink path."""
        sub = SequenceDAG()
        for v in self.labels:
            if v in chosen_vertices:
                sub.add_vertex(v, self.labels[v])
        for src in sub.labels:
            for dst in self.successors[src]:
                if dst in sub.labels and (chosen_edges is None or (src, dst) in chosen_edges):
                    sub.add_edge(src, dst)
        if sub.labels:
            sub.topological_order()
        return sub

    def graph_stats(self) -> dict[str, float | int]:
        return {
            "vertices": self.vertex_count,
            "edges": self.edge_count,
            "sources": len(self.sources),
            "sinks": len(self.sinks),
            "branch_vertices": sum(len(out) > 1 for out in self.successors.values()),
            "max_out_degree": max((len(out) for out in self.successors.values()), default=0),
        }

    def enumerate_paths(self, max_paths: int = 10000) -> Iterator[tuple[str, ...]]:
        """For tiny independent test graphs ONLY; not used by the aligner."""
        self.topological_order()
        emitted = 0
        stack: list[tuple[str, tuple[str, ...]]] = [(v, (v,)) for v in reversed(self.sources)]
        while stack:
            v, path = stack.pop()
            if not self.successors[v]:
                emitted += 1
                if emitted > max_paths:
                    raise ValueError("Path enumeration limit exceeded")
                yield path
            else:
                for nxt in reversed(self.successors[v]):
                    stack.append((nxt, path + (nxt,)))
