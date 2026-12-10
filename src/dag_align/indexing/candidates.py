"""Build valid, potentially suboptimal source-to-sink graph candidates.

A seed represents an existing k-vertex directed walk. For each selected seed,
construct a source-to-first-seed prefix and last-seed-to-sink suffix using
shortest-count graph paths. Union selected full paths. Every returned path is
valid in the ORIGINAL graph. The union is NOT guaranteed to contain the optimum.
"""
from __future__ import annotations
from dataclasses import dataclass
from dag_align.graph import SequenceDAG
from .kmer import KmerIndex


@dataclass
class CandidateSelection:
    graph: SequenceDAG | None
    hits: int
    selected_paths: int
    ignored_hits: int
    metadata: dict


def _shortest_anchors(graph: SequenceDAG):
    order = graph.topological_order()
    prefix_parent: dict[str, str | None] = {}
    prefix_length: dict[str, int] = {}
    suffix_next: dict[str, str | None] = {}
    suffix_length: dict[str, int] = {}
    for v in order:
        preds = graph.predecessors[v]
        chosen = min(preds, key=lambda u: (prefix_length[u], u)) if preds else None
        prefix_parent[v] = chosen
        prefix_length[v] = prefix_length[chosen] + 1 if chosen else 1
    for v in reversed(order):
        succs = graph.successors[v]
        chosen = min(succs, key=lambda u: (suffix_length[u], u)) if succs else None
        suffix_next[v] = chosen
        suffix_length[v] = suffix_length[chosen] + 1 if chosen else 1
    return prefix_parent, suffix_next


def _complete_seed_path(
    seed_path: tuple[str, ...],
    prefix_parent: dict[str, str | None],
    suffix_next: dict[str, str | None],
) -> tuple[str, ...]:
    prefix: list[str] = []
    v: str | None = seed_path[0]
    while v is not None:
        prefix.append(v)
        v = prefix_parent[v]
    prefix.reverse()
    suffix: list[str] = []
    v = suffix_next[seed_path[-1]]
    while v is not None:
        suffix.append(v)
        v = suffix_next[v]
    return tuple(prefix) + seed_path[1:] + tuple(suffix)


def select_candidates(
    graph: SequenceDAG,
    read: str,
    index: KmerIndex,
    *,
    max_paths: int = 24,
    max_hits: int = 20_000,
    max_seed_frequency: int = 10_000,
) -> CandidateSelection:
    if max_paths <= 0 or max_hits <= 0 or max_seed_frequency <= 0:
        raise ValueError("Candidate limits must be positive")
    if index.graph is not graph:
        raise ValueError("K-mer index must correspond to the original reference graph")
    hits: list[tuple[int, int, tuple[str, ...]]] = []
    ignored = 0
    for query_offset, code in index.query_codes(read):
        occurrences = index.occurrences.get(code, ())
        if len(occurrences) > max_seed_frequency:
            ignored += len(occurrences)
            continue
        for hit in occurrences:
            if len(hits) >= max_hits:
                ignored += 1
            else:
                hits.append((len(occurrences), query_offset, hit.path))
    if not hits:
        return CandidateSelection(None, 0, 0, ignored, {"index_truncated": index.truncated})
    hits.sort(key=lambda row: (row[0], row[1], row[2]))
    prefix_parent, suffix_next = _shortest_anchors(graph)
    selected: set[tuple[str, ...]] = set()
    for _, _, seed_path in hits:
        path = _complete_seed_path(seed_path, prefix_parent, suffix_next)
        selected.add(path)
        if len(selected) == max_paths:
            break
    chosen_nodes: set[str] = set()
    chosen_edges: set[tuple[str, str]] = set()
    for path in selected:
        chosen_nodes.update(path)
        chosen_edges.update(zip(path, path[1:]))
    subgraph = graph.induced_subgraph(chosen_nodes, chosen_edges)
    return CandidateSelection(
        subgraph,
        hits=len(hits),
        selected_paths=len(selected),
        ignored_hits=ignored,
        metadata={"index_truncated": index.truncated, "candidate_edges": subgraph.edge_count},
    )
