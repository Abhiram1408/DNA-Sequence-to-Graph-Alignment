"""Bounded graph-walk seeds on raw supported references, including cycles.

This module has no annotation dependency. It produces candidate positions only;
the existing DP engine aligns the extracted DAGs.
"""
from __future__ import annotations

from collections import Counter, defaultdict
from collections.abc import Iterable

from dag_align.preprocessing.reference import Position, ReferenceTraversal
from .kmer import BASE_BITS


class ReferenceKmerIndex:
    """Index all seeds, or only codes from an explicit batch of query sequences.

    Filtering changes storage, not graph-walk enumeration. At the first matching
    occurrence beyond the storage cap, stop and mark coverage incomplete. A
    complete filtered scan guarantees coverage only for this batch's seed codes.
    """
    def __init__(self, traversal: ReferenceTraversal, k: int = 15, max_occurrences: int = 250000,
                 *, batch_sequences: Iterable[str] | None = None):
        if not 1 <= k <= 31 or max_occurrences < 1:
            raise ValueError("Require 1 <= k <= 31 and positive occurrence budget")
        # None preserves the original full-index behavior; an empty batch is
        # an explicit filter retaining no seeds. Only read sequences enter here.
        self.mode = "full" if batch_sequences is None else "batch_filtered"
        self.query_codes = None
        if batch_sequences is not None:
            self.query_codes = set()
            mask = (1 << (2 * k)) - 1
            for sequence in batch_sequences:
                code = 0
                for i, base in enumerate(sequence):
                    if base not in BASE_BITS:
                        raise ValueError("Batch sequences must contain uppercase A/C/G/T only")
                    code = ((code << 2) | BASE_BITS[base]) & mask
                    if i + 1 >= k:
                        self.query_codes.add(code)
        self.scan_complete = False
        self.starts_scanned = 0
        self.walks_enumerated = 0
        self.limit_reason = None
        self.traversal = traversal
        self.k = k
        self.occurrences = defaultdict(list)
        self.count = 0
        self.truncated = False
        for segment, sequence in traversal.reference.segments.items():
            for offset in range(len(sequence)):
                self.starts_scanned += 1
                start = Position(segment, offset)
                stack = [(start, 1, BASE_BITS[sequence[offset]])]
                while stack:
                    p, length, code = stack.pop()
                    if length == k:
                        self.walks_enumerated += 1
                        if self.query_codes is not None and code not in self.query_codes:
                            continue
                        if self.count == max_occurrences:
                            self.truncated = True
                            self.limit_reason = "stored_occurrence_limit_exceeded"
                            return
                        self.occurrences[code].append(start)
                        self.count += 1
                    else:
                        for q in reversed(traversal.next(p)):
                            base = traversal.reference.segments[q.segment][q.offset]
                            stack.append((q, length + 1, (code << 2) | BASE_BITS[base]))

        self.scan_complete = True

    def candidates(self, sequence: str, max_candidates: int = 4, max_hits: int = 20000) -> tuple[list[Position], dict]:
        if max_candidates < 1 or max_hits < 1:
            raise ValueError("Candidate/hit budgets must be positive")
        votes = Counter()
        code = 0
        mask = (1 << (2 * self.k)) - 1
        hits = ignored = 0
        for i, base in enumerate(sequence):
            code = ((code << 2) | BASE_BITS[base]) & mask
            if i + 1 < self.k:
                continue
            query_offset = i + 1 - self.k
            for anchor in self.occurrences.get(code, ()):
                if hits >= max_hits:
                    ignored += 1
                    continue
                hits += 1
                for start in self.traversal.upstream_starts(anchor, query_offset):
                    votes[start] += 1
        ranked = sorted(votes, key=lambda p: (-votes[p], p))
        return ranked[:max_candidates], {
            "seed_hits": hits, "ignored_hits": ignored, "candidate_positions": len(ranked),
            "selected_candidates": min(len(ranked), max_candidates),
            "index_truncated": self.truncated, "k": self.k,
            "candidate_method": "seed-start votes after backward query-offset projection",
        }
