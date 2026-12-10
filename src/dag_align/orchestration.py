"""Shared algorithm controller: caches reference index, not per-read answers."""
from __future__ import annotations
import time
import tracemalloc
from dag_align.graph import SequenceDAG
from dag_align.models import SequenceRead, AlignmentResult
from dag_align.algorithms.dp import align_dp
from dag_align.algorithms.banded import align_banded
from dag_align.algorithms.optimized import align_seeded
from dag_align.indexing.kmer import KmerIndex

ALGORITHMS = ("baseline", "kmer", "banded", "combined")


class AlignmentController:
    def __init__(
        self,
        graph: SequenceDAG,
        *,
        k: int = 6,
        width: int = 16,
        max_candidates: int = 24,
        max_index_occurrences: int = 250_000,
        max_seed_hits: int = 20_000,
        fallback_full: bool = False,
    ):
        graph.topological_order()
        self.graph = graph
        self.k = k
        self.width = width
        self.max_candidates = max_candidates
        self.max_index_occurrences = max_index_occurrences
        self.max_seed_hits = max_seed_hits
        self.fallback_full = fallback_full
        self._index: KmerIndex | None = None
        self.index_construction_s = 0.0
        self.index_peak_python_kib = 0.0

    def ensure_index(self) -> KmerIndex:
        if self._index is None:
            tracing_already = tracemalloc.is_tracing()
            if not tracing_already:
                tracemalloc.start()
            t0 = time.perf_counter()
            try:
                self._index = KmerIndex(self.graph, self.k, self.max_index_occurrences)
            finally:
                self.index_construction_s = time.perf_counter() - t0
                _, peak = tracemalloc.get_traced_memory()
                self.index_peak_python_kib = round(peak / 1024, 3)
                if not tracing_already:
                    tracemalloc.stop()
        return self._index

    def align(self, read: SequenceRead, algorithm: str) -> AlignmentResult:
        if algorithm == "baseline":
            return align_dp(self.graph, read)
        if algorithm == "banded":
            return align_banded(self.graph, read, self.width)
        if algorithm in ("kmer", "combined"):
            return align_seeded(
                self.graph,
                read,
                self.ensure_index(),
                combined=(algorithm == "combined"),
                width=self.width,
                max_candidates=self.max_candidates,
                fallback_full=self.fallback_full,
                max_seed_hits=self.max_seed_hits,
            )
        raise ValueError(f"Unknown algorithm {algorithm!r}; choose one of {ALGORITHMS}")
