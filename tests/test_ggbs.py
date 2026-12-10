import json
import random
from pathlib import Path

import pytest

from dag_align.algorithms.dp import align_dp, edit_distance, validate_result
from dag_align.graph import SequenceDAG
from dag_align.models import SequenceRead
from dag_align.indexing.reference import ReferenceKmerIndex
from dag_align.preprocessing.annotations import (
    associate_reads, audit_annotation, infer_node_map, load_annotations,
)
from dag_align.preprocessing.collection import discover_collection, protect_sources, write_inventory
from dag_align.preprocessing.reference import (
    Link, Position, RawReference, ReferenceTraversal, extract_region, read_raw_gfa,
)
from dag_align.evaluation.ggbs import run_dataset_validation

LOCAL = "query_global_graph_local"


def chain(sequence):
    graph = SequenceDAG()
    for i, base in enumerate(sequence):
        graph.add_vertex(str(i), base)
        if i:
            graph.add_edge(str(i - 1), str(i))
    return graph


@pytest.mark.parametrize("query,expected", [("ACGT", 0), ("ACT", 1), ("ACGGT", 1), ("ATGT", 1), ("", 0)])
def test_local_boundaries_and_edits(query, expected):
    graph = chain("TTACGTAA")
    read = SequenceRead("r", query)
    result = align_dp(graph, read, mode=LOCAL)
    assert result.score == expected
    assert validate_result(graph, read, result)
    if query == "ACGT":
        assert result.path == ("2", "3", "4", "5")
        assert align_dp(graph, read).score == 4


def test_local_exact_against_independent_subpath_enumeration():
    rng = random.Random(501)
    for _ in range(100):
        graph = SequenceDAG()
        for i in range(rng.randint(1, 7)):
            graph.add_vertex(str(i), rng.choice("ACGT"))
        for i in range(graph.vertex_count):
            for j in range(i + 1, graph.vertex_count):
                if rng.random() < 0.35:
                    graph.add_edge(str(i), str(j))
        query = "".join(rng.choice("ACGT") for _ in range(rng.randint(0, 8)))
        strings = {""}
        for path in graph.enumerate_paths():
            sequence = graph.spell(path)
            strings.update(sequence[i:j] for i in range(len(sequence)) for j in range(i + 1, len(sequence) + 1))
        read = SequenceRead("r", query)
        result = align_dp(graph, read, mode=LOCAL)
        assert result.score == min(edit_distance(query, s) for s in strings)
        assert validate_result(graph, read, result)


def test_local_ties_and_invalid_modes():
    graph = chain("ACAC")
    result = align_dp(graph, SequenceRead("r", "AC"), mode=LOCAL)
    assert result.score == 0
    assert result.path in (("0", "1"), ("2", "3"))
    with pytest.raises(ValueError, match="mode"):
        align_dp(graph, SequenceRead("r", "A"), mode="local")


def test_unrolling_preserves_cycles_coordinates_and_branches(tmp_path):
    reference = RawReference({"a": "AC", "b": "G", "c": "T"}, [
        Link("a", "+", "b", "+", "0M"), Link("b", "+", "a", "+", "0M"),
        Link("a", "+", "c", "+", "0M"),
    ])
    assert reference.cyclic_components() == [["a", "b"]]
    traversal = ReferenceTraversal(reference)
    region = extract_region(traversal, [Position("a", 0)], 8)
    region.validate(traversal)
    assert region.metadata["excluded_frontier_transitions"] > 0
    copies = [c.copy for c in region.coordinates.values() if (c.segment, c.offset) == ("a", 0)]
    assert copies == [0, 3, 6]
    for path in region.graph.enumerate_paths():
        assert len(path) <= 8
    read = SequenceRead("cycle", "ACGACGAC")
    result = align_dp(region.graph, read, mode=LOCAL)
    assert result.score == 0
    assert validate_result(region.graph, read, result)
    region.write(tmp_path / "region")
    assert len(json.loads((tmp_path / "region/coordinates.json").read_text())["coordinates"]) == region.graph.vertex_count
    with pytest.raises(ValueError, match="budget"):
        extract_region(traversal, [Position("a", 0)], 8, max_vertices=2)
    with pytest.raises(ValueError, match="position"):
        extract_region(traversal, [Position("a", 2)], 8)


def test_raw_inspection_retains_unsupported_features(tmp_path):
    path = tmp_path / "g.gfa"
    path.write_text("S\ta\tAN\nS\tb\tAC\nL\ta\t-\tb\t+\t1M\nP\tp\ta-,b+\t1M\n")
    reference = read_raw_gfa(path)
    assert reference.inspect()["record_counts"]["P"] == 1
    assert set(reference.compatibility_issues()) == {"reverse_orientation", "nonzero_or_unknown_overlap", "non_ACGT_or_missing_sequence"}
    with pytest.raises(ValueError, match="Unsupported"):
        ReferenceTraversal(reference)
    path.write_text("S\ta\tA\nL\ta\t+\tmissing\t+\t0M\n")
    with pytest.raises(ValueError, match="missing"):
        read_raw_gfa(path)


def annotation(name, sequence, mappings):
    return {"name": name, "sequence": sequence, "identity": 1.0, "score": 110,
            "path": {"mapping": [
                {"position": {"node_id": str(node), "offset": str(offset)}, "rank": str(rank),
                 "edit": [{"from_length": length, "to_length": length}]}
                for rank, (node, offset, length) in enumerate(mappings, 1)]}}


def test_association_duplicate_sequences_and_nonconstant_names(tmp_path):
    annotations = [annotation("hash1", "AC", [(11, 0, 2)]), annotation("hash2", "AC", [(11, 0, 2)])]
    reads = [SequenceRead("1", "AC"), SequenceRead("2", "AC")]
    pairs = associate_reads(reads, annotations)
    assert pairs[0].association_id != pairs[1].association_id
    for filename, text in (("array.json", json.dumps(annotations)), ("records.jsonl", "\n".join(map(json.dumps, annotations)))):
        path = tmp_path / filename
        path.write_text(text)
        assert load_annotations(path) == annotations
    with pytest.raises(ValueError, match="count"):
        associate_reads(reads[:1], annotations)
    with pytest.raises(ValueError, match="sequence mismatch"):
        associate_reads([SequenceRead("1", "AA"), reads[1]], annotations)


def test_node_mapping_is_inferred_and_premature_exits_are_invalid():
    reference = RawReference({"1": "AAC", "2": "CGT"}, [Link("1", "+", "2", "+", "0M")])
    good = annotation("good", "AACCG", [(701, 0, 3), (702, 0, 2)])
    bad = annotation("bad", "AACG", [(701, 0, 2), (702, 0, 2)])
    pairs = associate_reads([SequenceRead("1", "AACCG"), SequenceRead("2", "AACG")], [good, bad])
    node_map = infer_node_map(reference, pairs)
    assert node_map == {"701": "1", "702": "2"}
    assert audit_annotation(reference, pairs[0], node_map)["valid"]
    audit = audit_annotation(reference, pairs[1], node_map)
    assert audit["sequence_matches"] and not audit["valid"]
    assert any(issue.startswith("premature_exit") for issue in audit["issues"])


def test_annotation_edits_reconstruct_query():
    record = annotation("edited", "ATTC", [(1, 0, 3)])
    record["path"]["mapping"][0]["edit"] = [
        {"from_length": 1, "to_length": 1},
        {"from_length": 1, "to_length": 1, "sequence": "T"},
        {"to_length": 1, "sequence": "T"},
        {"from_length": 1, "to_length": 1},
        {"from_length": 1},
    ]
    pair = associate_reads([SequenceRead("1", "ATTC")], [record])[0]
    audit = audit_annotation(RawReference({"1": "AGCA"}, []), pair, {"1": "1"})
    assert audit["valid"]
    assert len(audit["coordinates"]) == 4


def test_prefixed_segment_mapping_uses_sequence_evidence():
    reference = RawReference({"s1": "AA", "s2": "CG", "s3": "TT"}, [])
    pairs = associate_reads([SequenceRead("1", "CG")], [annotation("hash", "CG", [(502, 0, 2)])])
    assert infer_node_map(reference, pairs) == {"502": "s2"}
    ambiguous = RawReference({"s1": "CG", "s2": "CG"}, [])
    with pytest.raises(ValueError, match="explicit node map"):
        infer_node_map(ambiguous, pairs)


def test_reference_index_crosses_links_and_reports_limits():
    traversal = ReferenceTraversal(RawReference({"x": "AC", "y": "GT"}, [Link("x", "+", "y", "+", "0M")]))
    index = ReferenceKmerIndex(traversal, k=3)
    candidates, metadata = index.candidates("CGT")
    assert candidates[0] == Position("x", 1)
    assert metadata["seed_hits"] == 1
    assert ReferenceKmerIndex(traversal, k=3, max_occurrences=2).truncated is False
    assert ReferenceKmerIndex(traversal, k=3, max_occurrences=1).truncated is True
    assert index.candidates("TTT")[0] == []


def make_collection(tmp_path):
    root = tmp_path / "collection"
    for folder in ("graphs", "reads/short_match", "annotations/short_match"):
        (root / "raw" / folder).mkdir(parents=True)
    (root / "raw/graphs/custom.gfa").write_text("S\t1\tTTAC\nS\t2\tGTAA\nL\t1\t+\t2\t+\t0M\n")
    (root / "raw/reads/short_match/custom_reads.fa").write_text(">1\nACGT\n")
    ann = annotation("hash", "ACGT", [(501, 2, 2), (502, 0, 2)])
    (root / "raw/annotations/short_match/custom_reads.json").write_text(json.dumps([ann]))
    return root


def test_generic_collection_and_end_to_end_workloads(tmp_path):
    root = make_collection(tmp_path)
    collection = discover_collection(root)
    assert set(collection.datasets) == {"custom"}
    assert not collection.unmatched
    inventory = write_inventory(root, tmp_path / "manifest.json")
    assert inventory["datasets"][0]["read_sets"][0]["association"]["verified_records"] == 1
    for workload in ("oracle", "blind"):
        report = run_dataset_validation(root, "custom", tmp_path / workload, workload=workload, k=3, flank=1)
        assert report["summary"]["zero_edit_reads"] == 1
        assert report["summary"]["coordinate_paths_recovered"] == 1
        assert report["node_map"] == {"501": "1", "502": "2"}
    with pytest.raises(ValueError, match="raw"):
        protect_sources(root / "raw/output", collection.sources())


def test_real_ebola_associations_and_multisegment_baseline():
    root = Path(__file__).resolve().parents[1] / "data"
    if not list(root.glob("**/graphs/ebola.gfa")):
        pytest.skip("External GGBS collection is not installed")
    from dag_align.preprocessing.sequence_io import read_sequences
    dataset = discover_collection(root).datasets["ebola"]
    read_set = next(r for r in dataset.read_sets if r.condition == "short_match")
    pairs = associate_reads(read_sequences(read_set.reads), load_annotations(read_set.annotations))
    assert len(pairs) == 10000
    reference = read_raw_gfa(dataset.graph)
    node_map = infer_node_map(reference, pairs)
    assert node_map == {str(i + 100): str(i) for i in range(1, 8)}
    traversal = ReferenceTraversal(reference)
    for i in (0, 1, 97):
        audit = audit_annotation(reference, pairs[i], node_map)
        assert audit["valid"]
        region = extract_region(traversal, traversal.upstream_starts(audit["coordinates"][0], 10), 140)
        result = align_dp(region.graph, pairs[i].read, mode=LOCAL)
        assert result.score == 0
        assert validate_result(region.graph, pairs[i].read, result)
        assert [Position(c["segment"], c["offset"]) for c in region.recover(result.path)] == audit["coordinates"]
    assert not audit_annotation(reference, pairs[33], node_map)["valid"]
