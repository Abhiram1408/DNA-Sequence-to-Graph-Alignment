"""Bounded graph-walk 2-bit k-mer index, including across node boundaries.

Stores full k-vertex occurrence paths to guarantee seed walks are graph-valid.
The number of graph walks can grow exponentially with branching; a hard
occurrence limit prevents uncontrolled materialization and is reported.
"""
from __future__ import annotations
from collections import defaultdict
from dataclasses import dataclass
from dag_align.graph import SequenceDAG

BASE_BITS = {"A": 0, "C": 1, "G": 2, "T": 3}


@dataclass(frozen=True)
class KmerOccurrence:
    path: tuple[str, ...]


class KmerIndex:
    def __init__(self, graph: SequenceDAG, k: int, max_occurrences: int = 250_000):
        if not 1 <= k <= 31:
            raise ValueError("k must be between 1 and 31")
        if max_occurrences <= 0:
            raise ValueError("max_occurrences must be positive")
        graph.topological_order()
        self.graph = graph
        self.k = k
        self.max_occurrences = max_occurrences
        self.occurrences: dict[int, list[KmerOccurrence]] = defaultdict(list)
        self.count = 0
        self.truncated = False
        self._build()

    def _build(self) -> None:
        for start in self.graph.topological_order():
            bits = BASE_BITS[self.graph.labels[start]]
            stack: list[tuple[str, tuple[str, ...], int]] = [(start, (start,), bits)]
            while stack:
                v, path, code = stack.pop()
                if len(path) == self.k:
                    self.occurrences[code].append(KmerOccurrence(path))
                    self.count += 1
                    if self.count >= self.max_occurrences:
                        self.truncated = True
                        return
                    continue
                for nxt in reversed(self.graph.successors[v]):
                    stack.append((nxt, path + (nxt,), (code << 2) | BASE_BITS[self.graph.labels[nxt]]))

    def query_codes(self, read: str):
        """Yield (0-based query offset, packed k-mer) in O(m) time."""
        mask = (1 << (2 * self.k)) - 1
        code = 0
        for i, char in enumerate(read):
            code = ((code << 2) | BASE_BITS[char]) & mask
            if i + 1 >= self.k:
                yield i + 1 - self.k, code

    @property
    def distinct_kmers(self) -> int:
        return len(self.occurrences)
