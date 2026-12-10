"""K-mer + exact DP, and k-mer + graph-aware restricted DP."""
from __future__ import annotations
from dag_align.graph import SequenceDAG
from dag_align.models import SequenceRead, AlignmentResult
from dag_align.indexing.kmer import KmerIndex
from dag_align.indexing.candidates import select_candidates
from .dp import align_dp
from .banded import build_graph_bands


def align_seeded(
    graph: SequenceDAG,
    read: SequenceRead,
    index: KmerIndex,
    *,
    combined: bool = False,
    width: int = 16,
    max_candidates: int = 24,
    fallback_full: bool = False,
    max_seed_hits: int = 20000,
) -> AlignmentResult:
    name = "combined" if combined else "kmer"
    selected = select_candidates(graph, read.sequence, index, max_paths=max_candidates, max_hits=max_seed_hits)
    if selected.graph is None:
        if fallback_full:
            result = align_dp(graph, read, algorithm=name)
            result.metadata["fallback"] = "full_dp_no_seed"
        else:
            result = AlignmentResult(read.read_id, name, None, status="no_candidates")
    else:
        if combined:
            bands = build_graph_bands(selected.graph, len(read.sequence), width)
            result = align_dp(selected.graph, read, algorithm=name, bands=bands.bounds)
        else:
            result = align_dp(selected.graph, read, algorithm=name)
        if result.status != "ok" and fallback_full:
            result = align_dp(graph, read, algorithm=name)
            result.metadata["fallback"] = "full_dp_no_complete_path"
        result.candidate_vertices = selected.graph.vertex_count
    result.metadata.update({
        "k": index.k,
        "index_occurrences": index.count,
        "index_truncated": index.truncated,
        "seed_hits": selected.hits,
        "seed_hits_ignored": selected.ignored_hits,
        "candidate_paths": selected.selected_paths,
        "candidate_edges": selected.metadata.get("candidate_edges", 0),
    })
    if combined:
        result.metadata["band_width"] = width
    return result
