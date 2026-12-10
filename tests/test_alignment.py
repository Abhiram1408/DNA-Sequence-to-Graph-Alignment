import random
import pytest
from dag_align.graph import SequenceDAG
from dag_align.models import SequenceRead
from dag_align.algorithms.dp import align_dp, edit_distance, validate_result
from dag_align.algorithms.banded import align_banded, build_graph_bands
from dag_align.algorithms.optimized import align_seeded
from dag_align.indexing.kmer import KmerIndex


def chain(bases: str) -> SequenceDAG:
    g = SequenceDAG()
    for i, base in enumerate(bases):
        g.add_vertex(f"v{i}", base)
        if i:
            g.add_edge(f"v{i-1}", f"v{i}")
    return g


@pytest.mark.parametrize("query,score", [("ACGT",0),("ATGT",1),("ACGGT",1),("ACT",1),("",4),("T",3)])
def test_baseline_global_edit_distance(query, score):
    g = chain("ACGT")
    read = SequenceRead("r", query)
    result = align_dp(g, read)
    assert result.score == score
    assert validate_result(g, read, result)


def test_choose_right_branch():
    g = SequenceDAG()
    for v,base in (("a","A"),("c","C"),("t","T"),("g","G")):
        g.add_vertex(v,base)
    for a,b in (("a","c"),("a","t"),("c","g"),("t","g")):
        g.add_edge(a,b)
    read = SequenceRead("r", "ATG")
    result = align_dp(g,read)
    assert result.score == 0
    assert result.path == ("a", "t", "g")
    assert validate_result(g,read,result)
    band = align_banded(g,read,width=3)
    assert band.score == result.score
    assert band.dp_states <= result.dp_states
    seeded = align_seeded(g,read,KmerIndex(g,2))
    assert seeded.score == 0
    assert validate_result(g,read,seeded)
    combined = align_seeded(g,read,KmerIndex(g,2),combined=True,width=3)
    assert combined.score == 0
    assert validate_result(g,read,combined)


def test_no_seed_clearly_reported():
    g = chain("ACGT")
    result = align_seeded(g,SequenceRead("r","TTTT"),KmerIndex(g,4))
    assert result.status == "no_candidates"
    assert result.score is None


def test_wide_band_matches_exact():
    g = chain("ACGTC")
    for query in ("", "A", "ACGTC", "ACGTTTC", "TTTTT"):
        read = SequenceRead("r", query)
        exact = align_dp(g, read)
        banded = align_banded(g,read,width=len(query))
        assert banded.score == exact.score
        assert validate_result(g,read,banded)


def test_cycle_rejected():
    g = chain("AC")
    g.add_edge("v1","v0")
    with pytest.raises(ValueError, match="cycle"):
        g.topological_order()
    with pytest.raises(ValueError, match="cycle"):
        align_dp(g,SequenceRead("r","AC"))


def test_small_random_dags_exhaustively_verified():
    """Independent path enumeration + Levenshtein validates exact recurrence."""
    rng = random.Random(804)
    for _ in range(100):
        g = SequenceDAG()
        n = rng.randint(1,7)
        for i in range(n):
            g.add_vertex(str(i), rng.choice("ACGT"))
        for i in range(n):
            for j in range(i+1,n):
                if rng.random() < 0.28:
                    g.add_edge(str(i),str(j))
        read = SequenceRead("rnd","".join(rng.choice("ACGT") for _ in range(rng.randint(0,8))))
        expected = min(edit_distance(read.sequence,g.spell(path)) for path in g.enumerate_paths())
        result = align_dp(g,read)
        assert result.score == expected
        assert validate_result(g,read,result)
        banded = align_banded(g,read,width=len(read.sequence))
        assert banded.score == expected


def test_seed_walks_span_graph_boundaries():
    g = chain("ACGT")
    index = KmerIndex(g,k=3)
    matches = list(index.query_codes("CGT"))
    assert len(matches) == 1
    assert index.occurrences[matches[0][1]][0].path == ("v1","v2","v3")
    assert index.count == 2


def test_index_truncation_visible():
    g = chain("ACGT")
    idx = KmerIndex(g,k=2,max_occurrences=1)
    assert idx.truncated is True
    assert idx.count == 1
