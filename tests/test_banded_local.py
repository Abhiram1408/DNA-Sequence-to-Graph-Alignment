"""Banded DP mode semantics and exactness only when all states are included."""
import random

import pytest

from dag_align.algorithms.banded import align_banded, build_graph_bands
from dag_align.algorithms.dp import align_dp, validate_result
from dag_align.graph import SequenceDAG
from dag_align.models import SequenceRead


LOCAL = "query_global_graph_local"


def chain(sequence):
    graph = SequenceDAG()
    for i, base in enumerate(sequence):
        graph.add_vertex(f"v{i}", base)
        if i:
            graph.add_edge(f"v{i - 1}", f"v{i}")
    return graph


@pytest.mark.parametrize("query,score,edit", [
    ("ACGTAC", 0, None),
    ("ACGCAC", 1, "X"),
    ("ACGGTAC", 1, "I"),
    ("ACTAC", 1, "D"),
])
def test_local_restricted_band_matches_and_edits(query, score, edit):
    graph = chain("TTACGTACGG")
    read = SequenceRead("r", query)
    result = align_banded(graph, read, width=2, mode=LOCAL)
    exact = align_dp(graph, read, mode=LOCAL)
    assert result.score == exact.score == score
    assert validate_result(graph, read, result)
    assert result.path[0] not in graph.sources
    assert result.path[-1] not in graph.sinks
    if edit:
        assert edit in result.operations
    assert result.dp_states < exact.dp_states
    assert result.metadata["alignment_mode"] == LOCAL
    assert result.metadata["band_restricted"] is True
    assert result.metadata["optimality_guaranteed"] is False
    assert result.metadata["optimality_scope"] == "selected_states"


def test_local_branch_choice_with_internal_endpoints():
    graph = SequenceDAG()
    for v, base in (("prefix", "T"), ("a", "A"), ("c", "C"),
                    ("t", "T"), ("g", "G"), ("suffix", "C")):
        graph.add_vertex(v, base)
    for src, dst in (("prefix", "a"), ("a", "c"), ("a", "t"),
                     ("c", "g"), ("t", "g"), ("g", "suffix")):
        graph.add_edge(src, dst)
    read = SequenceRead("branch", "ATG")
    result = align_banded(graph, read, width=1, mode=LOCAL)
    assert result.score == align_dp(graph, read, mode=LOCAL).score == 0
    assert result.path == ("a", "t", "g")
    assert result.operations == ("M", "M", "M")
    assert validate_result(graph, read, result)


@pytest.mark.parametrize("mode", ["global", LOCAL])
def test_full_band_covers_unequal_depths_and_matches_exact(mode):
    graph = chain("ACGTACGTAC")
    graph.add_vertex("isolated", "T")
    for query in ("", "A", "T", "ACGT", "ACGTACGTAC", "GGACGTACGTACGG"):
        read = SequenceRead("r", query)
        plan = build_graph_bands(graph, len(query), len(query))
        assert set(plan.bounds.values()) == {(0, len(query))}
        result = align_banded(graph, read, width=len(query), mode=mode)
        exact = align_dp(graph, read, mode=mode)
        assert (result.score, result.path, result.operations) == (exact.score, exact.path, exact.operations)
        assert result.dp_states == exact.dp_states == graph.vertex_count * (len(query) + 1)
        assert validate_result(graph, read, result)
        assert result.metadata["band_restricted"] is False
        assert result.metadata["optimality_guaranteed"] is True
        assert result.metadata["optimality_scope"] == "selected_dag"


def test_full_band_random_dag_equivalence_for_both_modes():
    rng = random.Random(501)
    for _ in range(100):
        graph = SequenceDAG()
        for i in range(rng.randint(1, 8)):
            graph.add_vertex(str(i), rng.choice("ACGT"))
        for i in range(graph.vertex_count):
            for j in range(i + 1, graph.vertex_count):
                if rng.random() < 0.3:
                    graph.add_edge(str(i), str(j))
        read = SequenceRead("r", "".join(rng.choice("ACGT") for _ in range(rng.randint(0, 10))))
        for mode in ("global", LOCAL):
            exact = align_dp(graph, read, mode=mode)
            result = align_banded(graph, read, width=len(read.sequence), mode=mode)
            assert (result.score, result.path, result.operations) == (exact.score, exact.path, exact.operations)
            assert validate_result(graph, read, result)


def test_narrow_local_band_can_be_suboptimal_but_does_not_claim_exactness():
    graph = chain("ACGTAAAA")
    read = SequenceRead("r", "ACGT")
    exact = align_dp(graph, read, mode=LOCAL)
    result = align_banded(graph, read, width=0, mode=LOCAL)
    assert exact.score == 0
    assert result.score > exact.score
    assert validate_result(graph, read, result)
    assert result.metadata["optimality_guaranteed"] is False
    assert result.metadata["optimality_scope"] == "selected_states"


def test_no_complete_graph_traceback_preserves_local_empty_path_semantics():
    graph = chain("AC")
    graph.add_vertex("isolated", "G")
    read = SequenceRead("r", "ACACACACAC")
    # Scaled centers are 7 and 13: width zero excludes i=m from every vertex.
    plan = build_graph_bands(graph, len(read.sequence), 0)
    assert all(not lo <= len(read.sequence) <= hi for lo, hi in plan.bounds.values())
    local = align_banded(graph, read, width=0, mode=LOCAL)
    assert local.status == "ok"
    assert local.path == ()
    assert local.score == len(read.sequence)
    assert local.operations == ("I",) * len(read.sequence)
    assert validate_result(graph, read, local)
    assert local.metadata["empty_reference_alignment"] is True
    assert local.metadata["optimality_guaranteed"] is False
    assert "no graph position" in local.metadata["note"]
    assert align_dp(graph, read, mode=LOCAL).score < local.score
    global_result = align_banded(graph, read, width=0)
    assert global_result.status == "no_alignment"
    assert global_result.score is None
    assert global_result.metadata["optimality_guaranteed"] is False


def test_local_empty_query_and_leading_trailing_insertions():
    graph = chain("AC")
    empty = SequenceRead("empty", "")
    result = align_banded(graph, empty, width=0, mode=LOCAL)
    assert (result.score, result.path, result.operations) == (0, (), ())
    assert validate_result(graph, empty, result)
    read = SequenceRead("insertions", "TACG")
    result = align_banded(graph, read, width=4, mode=LOCAL)
    assert result.score == 2
    assert result.operations == ("I", "M", "M", "I")
    assert validate_result(graph, read, result)


def test_global_default_and_argument_validation():
    graph = chain("ACGT")
    read = SequenceRead("r", "ACT")
    assert align_banded(graph, read, 1).to_dict() == align_banded(graph, read, 1, mode="global").to_dict()
    with pytest.raises(ValueError, match="width"):
        align_banded(graph, read, width=-1, mode=LOCAL)
    with pytest.raises(ValueError, match="mode"):
        align_banded(graph, read, mode="local")
