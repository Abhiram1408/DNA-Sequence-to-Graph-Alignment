"""Graph-aware state selection for restricted DAG DP.

For a graph vertex v, min_depth/max_depth bound the lengths of source-to-v
paths. Their midpoint gives a rough coordinate, scaled to query length.
Selected query indices lie within +-width of that coordinate.

This is deliberately a HEURISTIC band: valid result != proof of optimality.
It exposes the expected speed/accuracy trade-off to the research framework.
The same depth estimate is used for graph-local alignment; it is not anchored
to a known query start and narrow bands can exclude the best local subpath.
Widths at least the query length explicitly include every DP state.
"""
from __future__ import annotations
from dataclasses import dataclass
from dag_align.graph import SequenceDAG
from dag_align.models import SequenceRead, AlignmentResult
from .dp import align_dp


@dataclass(frozen=True)
class BandPlan:
    bounds: dict[str, tuple[int, int]]
    reference_length_estimate: float
    width: int


def build_graph_bands(graph: SequenceDAG, read_length: int, width: int) -> BandPlan:
    if width < 0:
        raise ValueError("Band width must be >= 0")
    topo = graph.topological_order()
    min_depth: dict[str, int] = {}
    max_depth: dict[str, int] = {}
    for v in topo:
        preds = graph.predecessors[v]
        min_depth[v] = (min(min_depth[u] for u in preds) if preds else 0) + 1
        max_depth[v] = (max(max_depth[u] for u in preds) if preds else 0) + 1
    min_ref = min(min_depth[v] for v in graph.sinks)
    max_ref = max(max_depth[v] for v in graph.sinks)
    ref_length = (min_ref + max_ref) / 2
    # Unequal path lengths can put scaled centers beyond read_length. Do not
    # rely on center +/- width to make a query-length band unrestricted.
    if width >= read_length:
        return BandPlan({v: (0, read_length) for v in topo}, ref_length, width)
    band: dict[str, tuple[int, int]] = {}
    for v in topo:
        center_depth = (min_depth[v] + max_depth[v]) / 2
        center = round(center_depth * read_length / ref_length)
        band[v] = (max(0, center - width), min(read_length, center + width))
    return BandPlan(band, ref_length, width)


def align_banded(
    graph: SequenceDAG,
    read: SequenceRead,
    width: int = 16,
    *,
    mode: str = "global",
) -> AlignmentResult:
    """Restrict the existing exact recurrence without changing its semantics.

    ``global`` remains the default. ``query_global_graph_local`` allows any
    reference endpoints but consumes the entire query, including leading/trailing
    insertions. As in exact DP, an empty reference path is valid in local mode:
    if no complete-query graph traceback survives, all query bases are insertions.
    Such a result is not evidence of a successful genomic placement.

    Restricted results are optimal only within the selected states and are
    explicitly marked as lacking a DAG-wide optimality guarantee. No automatic
    full-DP retry is performed. A full band delegates to unrestricted exact DP.
    """
    plan = build_graph_bands(graph, len(read.sequence), width)
    unrestricted = all(lo == 0 and hi == len(read.sequence) for lo, hi in plan.bounds.values())
    result = align_dp(
        graph, read, algorithm="banded",
        bands=None if unrestricted else plan.bounds, mode=mode,
    )
    result.metadata.update({
        "band_width": width,
        "reference_length_estimate": plan.reference_length_estimate,
        "band_restricted": not unrestricted,
        "optimality_guaranteed": unrestricted and result.status == "ok",
        "optimality_scope": "selected_dag" if unrestricted else "selected_states",
    })
    if mode == "query_global_graph_local":
        empty_reference = result.status == "ok" and not result.path
        result.metadata["empty_reference_alignment"] = empty_reference
        if empty_reference and read.sequence:
            result.metadata["note"] = "Empty reference path: the complete query is consumed as insertions; no graph position is recovered"
    return result
