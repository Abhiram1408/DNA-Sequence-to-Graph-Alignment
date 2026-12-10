"""Global minimum-edit-distance alignment to a source-to-sink DAG path.

Let D[i,v] be optimal cost to consume query[:i] and a source-to-v path,
INCLUDING the nucleotide at v. With u in pred(v):
  D[i,v] = min(D[i-1,v]+1,            # query insertion
               D[i,u]+1,              # reference deletion
               D[i-1,u]+[S[i-1]!=label(v)])  # match/substitution
A virtual pre-source has D[i,SRC]=i, allowing insertions before the path.
Source-to-sink restriction is enforced by selecting only original sinks.
Time full: O(m(V+E)); memory with traceback O(mV + V+E).

In query_global_graph_local mode, SRC is also a predecessor of every vertex
and every vertex is a possible endpoint. SRC itself is an additional endpoint
for an empty reference subpath. All m query characters must still be consumed.
"""
from __future__ import annotations
from collections.abc import Mapping
from dag_align.graph import SequenceDAG
from dag_align.models import SequenceRead, AlignmentResult

SRC = "\0virtual_source"  # distinct from every user vertex ID
INF = float("inf")


def align_dp(
    graph: SequenceDAG,
    read: SequenceRead,
    *,
    algorithm: str = "baseline",
    bands: Mapping[str, tuple[int, int]] | None = None,
    mode: str = "global",
) -> AlignmentResult:
    """Exact with bands=None; approximate/restricted when bands supplied.

    Stores only reachable state scores/tracebacks, so a restricted run uses
    O(A + V+E) DP + graph memory for A evaluated active states.
    """
    if mode not in ("global", "query_global_graph_local"):
        raise ValueError(f"Unknown alignment mode: {mode}")
    local = mode == "query_global_graph_local"
    order = graph.topological_order()
    if SRC in graph.labels:
        raise ValueError("Reference uses reserved virtual-source identifier")
    m = len(read.sequence)
    score: dict[str, dict[int, int]] = {}
    traceback: dict[tuple[str, int], tuple[str, int, str]] = {}
    attempted = 0
    transitions = 0

    def value(v: str, i: int) -> int | float:
        if v == SRC:
            return i
        return score[v].get(i, INF)

    for v in order:
        row: dict[int, int] = {}
        score[v] = row
        # An independent virtual-source edge permits a start at every base.
        # Its cost i preserves leading query insertions; query clipping is forbidden.
        preds = (graph.predecessors[v] + [SRC]) if local else (graph.predecessors[v] or [SRC])
        lo, hi = (0, m) if bands is None else bands.get(v, (1, 0))
        lo = max(0, lo)
        hi = min(m, hi)
        if lo > hi:
            continue
        for i in range(lo, hi + 1):
            attempted += 1
            best: int | float = INF
            back: tuple[str, int, str] | None = None
            # Tie-break preference: match/substitution, then deletion, then insertion.
            if i >= 1:
                mismatch_cost = int(read.sequence[i - 1] != graph.labels[v])
                operation = "M" if mismatch_cost == 0 else "X"
                for u in preds:
                    transitions += 1
                    cand = value(u, i - 1) + mismatch_cost
                    if cand < best:
                        best, back = cand, (u, i - 1, operation)
            for u in preds:
                transitions += 1
                cand = value(u, i) + 1
                if cand < best:
                    best, back = cand, (u, i, "D")
            if i >= 1:
                transitions += 1
                cand = row.get(i - 1, INF) + 1
                if cand < best:
                    best, back = cand, (v, i - 1, "I")
            if best != INF and back is not None:
                row[i] = int(best)
                traceback[(v, i)] = back

    finals = [(score[v].get(m, INF), v) for v in (order if local else graph.sinks)]
    if local:
        # Empty reference subpath: all query bases are insertions.
        finals.append((m, SRC))
    cost, last = min(finals, key=(lambda pair: pair[0]) if local else (lambda pair: (pair[0], pair[1])))
    if cost == INF:
        return AlignmentResult(
            read_id=read.read_id,
            algorithm=algorithm,
            score=None,
            status="no_alignment",
            dp_states=attempted,
            transitions_checked=transitions,
            metadata={"alignment_mode": mode, "note": "No complete query traceback survives the selected state restrictions"},
        )

    path_reversed: list[str] = []
    operations_reversed: list[str] = []
    v, i = last, m
    while v != SRC:
        predecessor, previous_i, op = traceback[(v, i)]
        operations_reversed.append(op)
        if op != "I":
            path_reversed.append(v)
        v, i = predecessor, previous_i
    # Source DP D[i,SRC]=i includes i leading insertions, if any.
    operations_reversed.extend("I" for _ in range(i))
    result = AlignmentResult(
        read_id=read.read_id,
        algorithm=algorithm,
        score=int(cost),
        path=tuple(reversed(path_reversed)),
        operations=tuple(reversed(operations_reversed)),
        dp_states=attempted,
        transitions_checked=transitions,
        metadata={"alignment_mode": mode, "optimality_scope": "selected_dag" if bands is None else "selected_states"},
    )
    return result


def edit_distance(a: str, b: str) -> int:
    """Independent ordinary sequence edit distance used in exhaustive tests."""
    previous = list(range(len(b) + 1))
    for i, char_a in enumerate(a, start=1):
        row = [i]
        for j, char_b in enumerate(b, start=1):
            row.append(min(previous[j] + 1, row[j - 1] + 1, previous[j - 1] + (char_a != char_b)))
        previous = row
    return previous[-1]


def validate_result(graph: SequenceDAG, read: SequenceRead, result: AlignmentResult) -> bool:
    """Check graph-valid path, edit transcript, query consumption, score."""
    if result.status != "ok" or result.score is None:
        return False
    mode = result.metadata.get("alignment_mode", "global")
    if mode not in ("global", "query_global_graph_local"):
        return False
    if not graph.validate_path(result.path, local=(mode == "query_global_graph_local")):
        return False
    reference = graph.spell(result.path)
    ref_pos = query_pos = edits = 0
    for op in result.operations:
        if op in ("M", "X"):
            if ref_pos >= len(reference) or query_pos >= len(read.sequence):
                return False
            match = reference[ref_pos] == read.sequence[query_pos]
            if (op == "M") != match:
                return False
            edits += 0 if match else 1
            ref_pos += 1
            query_pos += 1
        elif op == "I":
            if query_pos >= len(read.sequence):
                return False
            edits += 1
            query_pos += 1
        elif op == "D":
            if ref_pos >= len(reference):
                return False
            edits += 1
            ref_pos += 1
        else:
            return False
    return ref_pos == len(reference) and query_pos == len(read.sequence) and edits == result.score
