"""Process-local, compatibility-checked reference/index preparation for GGBS."""
from __future__ import annotations

from dataclasses import dataclass
import hashlib
from pathlib import Path
import time
import tracemalloc
from collections.abc import Iterable

from dag_align.indexing.kmer import BASE_BITS
from dag_align.indexing.reference import ReferenceKmerIndex
from dag_align.preprocessing.collection import fingerprint
from dag_align.preprocessing.reference import ReferenceTraversal, read_raw_gfa


def _integrity(index):
    """Detect changes to the prepared graph, traversal, or stored seed contents."""
    digest = hashlib.sha256()
    reference = index.traversal.reference
    for item in (reference.segments.items(), reference.links, reference.records,
                 index.traversal.successors.items(), index.traversal.predecessors.items(),
                 index.occurrences.items()):
        for value in item:
            digest.update(repr(value).encode())
            digest.update(b'\n')
    digest.update(repr((index.k, index.mode, index.count, index.starts_scanned,
                        index.walks_enumerated, index.limit_reason)).encode())
    digest.update(repr(None if index.query_codes is None else sorted(index.query_codes)).encode())
    return digest.hexdigest()


@dataclass(frozen=True)
class PreparedReferenceIndex:
    """Create through prepare_reference_index; do not mutate contained objects.

    Costs describe shared preparation, not each subsequent validation call.
    """
    index: ReferenceKmerIndex
    reference_sha256: str
    k: int
    mode: str
    max_occurrences: int
    construction_s: float
    peak_python_kib: float | None
    integrity: str

    @property
    def reference(self):
        return self.index.traversal.reference

    def validate(self, graph_fingerprint, *, k, mode, max_occurrences, sequences):
        if graph_fingerprint['sha256'] != self.reference_sha256:
            raise ValueError('Prepared index reference identity mismatch')
        if (k, mode, max_occurrences) != (self.k, self.mode, self.max_occurrences):
            raise ValueError('Prepared index k, mode, or occurrence limit mismatch')
        if self.index.k != k or self.index.mode != mode:
            raise ValueError('Prepared index configuration changed')
        if self.index.truncated or not self.index.scan_complete:
            raise ValueError('Cannot reuse an incomplete prepared index')
        if _integrity(self.index) != self.integrity:
            raise ValueError('Prepared reference/index contents changed')
        if mode == 'batch_filtered':
            mask = (1 << (2 * k)) - 1
            for sequence in sequences:
                code = 0
                for i, base in enumerate(sequence):
                    code = ((code << 2) | BASE_BITS[base]) & mask
                    if i + 1 >= k and code not in self.index.query_codes:
                        raise ValueError('Prepared index lacks batch query-seed coverage')


def prepare_reference_index(graph_path: str | Path, *, k: int = 15,
                            index_mode: str = 'full', max_index_occurrences: int = 250000,
                            batch_sequences: Iterable[str] | None = None,
                            profile_index_memory: bool = False) -> PreparedReferenceIndex:
    """Build once for run_dataset_validation(..., prepared_index=prepared).

    Batch-filtered preparation requires read sequences, never annotations.
    Reuse accepts any batch whose seed codes are covered by the prepared batch.
    """
    if tracemalloc.is_tracing():
        raise RuntimeError('Index preparation requires tracemalloc disabled')
    if index_mode not in ('full', 'batch_filtered'):
        raise ValueError('Index mode must be full or batch_filtered')
    if index_mode == 'batch_filtered' and batch_sequences is None:
        raise ValueError('Batch-filtered preparation requires batch sequences')
    graph_path = Path(graph_path)
    source = fingerprint(graph_path)
    traversal = ReferenceTraversal(read_raw_gfa(graph_path))
    batch = tuple(batch_sequences) if index_mode == 'batch_filtered' else None

    def build():
        return ReferenceKmerIndex(traversal, k, max_index_occurrences, batch_sequences=batch)

    start = time.perf_counter()
    index = build()
    seconds = time.perf_counter() - start
    if index.truncated or not index.scan_complete:
        raise ValueError('Cannot prepare an incomplete index: occurrence limit exceeded')
    peak = None
    if profile_index_memory:
        tracemalloc.start()
        try:
            replay = build()
            _, peak_bytes = tracemalloc.get_traced_memory()
            peak = peak_bytes / 1024
            del replay
        finally:
            tracemalloc.stop()
    if fingerprint(graph_path) != source:
        raise ValueError('Reference changed during index preparation')
    return PreparedReferenceIndex(index, source['sha256'], k, index_mode,
                                  max_index_occurrences, seconds, peak, _integrity(index))
