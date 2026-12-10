"""Algorithm selection and same-region score validation through the GGBS workflow."""
import json
from pathlib import Path

import pytest

from dag_align.cli import build_parser, main
from dag_align.evaluation import ggbs
from dag_align.models import AlignmentResult


def make_collection(tmp_path):
    root = tmp_path / "collection"
    for directory in ("graphs", "reads/short_match", "annotations/short_match"):
        (root / "raw" / directory).mkdir(parents=True)
    (root / "raw/graphs/custom.gfa").write_text("S\t1\tTTAC\nS\t2\tGTAA\nL\t1\t+\t2\t+\t0M\n")
    (root / "raw/reads/short_match/custom_reads.fa").write_text(">1\nACGT\n")
    record = {"name": "hash", "sequence": "ACGT", "path": {"mapping": [
        {"position": {"node_id": "501", "offset": "2"}, "edit": [{"from_length": 2, "to_length": 2}]},
        {"position": {"node_id": "502"}, "edit": [{"from_length": 2, "to_length": 2}]},
    ]}}
    (root / "raw/annotations/short_match/custom_reads.json").write_text(json.dumps([record]))
    return root


def region_contents(directory):
    return {str(p.relative_to(directory)): p.read_bytes() for p in directory.rglob("*") if p.is_file()}


@pytest.mark.parametrize("workload", ["oracle", "blind"])
def test_full_band_matches_default_exact_on_identical_regions(tmp_path, workload):
    root = make_collection(tmp_path)
    exact = ggbs.run_dataset_validation(root, "custom", tmp_path / "exact", workload=workload, k=3)
    banded = ggbs.run_dataset_validation(root, "custom", tmp_path / "banded", workload=workload,
                                         k=3, algorithm="banded", band_width=4)
    assert exact["algorithm"] == "exact"
    assert exact["parameters"]["band_width"] is None
    assert exact["alignments"][0]["exact_verification_s"] == 0
    assert banded["parameters"]["band_width"] == 4
    assert region_contents(tmp_path / "exact/regions") == region_contents(tmp_path / "banded/regions")
    left, right = exact["alignments"][0], banded["alignments"][0]
    for key in ("score", "coordinates", "operations", "best_candidate", "dp_states"):
        assert left[key] == right[key]
    assert right["score"] == right["exact_score"] == right["selected_region_exact_score"] == 0
    assert right["score_difference"] == 0
    assert right["optimal_score_agreement"] is True
    assert right["optimality_guaranteed"] is True
    assert right["alignment_metadata"]["band_restricted"] is False
    assert right["coordinate_path_recovered"] is True
    assert right["candidate_alignments"][0]["optimal_score_agreement"] is True
    assert right["exact_verification_s"] > 0
    assert banded["summary"]["optimal_score_agreements"] == 1


def test_cli_selection_and_narrow_score_difference(tmp_path):
    root = make_collection(tmp_path)
    args = build_parser().parse_args(["ggbs-validate", "--dataset", "custom", "--output", "unused"])
    assert args.algorithm == "exact" and args.band_width == 16
    output = tmp_path / "narrow"
    assert main(["ggbs-validate", "--root", str(root), "--dataset", "custom",
                 "--algorithm", "banded", "--band-width", "0", "--output", str(output)]) == 0
    report = json.loads((output / "report.json").read_text())
    row = report["alignments"][0]
    assert row["status"] == "ok"
    assert row["score"] > row["exact_score"] == 0
    assert row["score_difference"] == row["score"] - row["exact_score"]
    assert row["optimal_score_agreement"] is False
    assert row["optimality_guaranteed"] is False
    assert row["optimality_scope"] == "selected_states"
    assert row["alignment_metadata"]["band_restricted"] is True
    assert report["summary"]["score_disagreements"] == 1


def test_failed_banded_candidate_is_reported_without_fallback(tmp_path, monkeypatch):
    root = make_collection(tmp_path)
    def fail(graph, read, **kwargs):
        return AlignmentResult(read.read_id, "banded", None, status="no_alignment", dp_states=7,
                               metadata={"alignment_mode": ggbs.LOCAL_MODE, "optimality_scope": "selected_states"})
    monkeypatch.setattr(ggbs, "align_banded", fail)
    report = ggbs.run_dataset_validation(root, "custom", tmp_path / "failure", algorithm="banded", band_width=0)
    row = report["alignments"][0]
    assert row["status"] == "no_alignment" and row["score"] is None
    assert row["exact_score"] == 0 and row["score_difference"] is None
    assert row["optimal_score_agreement"] is False
    assert row["dp_states"] == 7
    assert row["candidate_alignments"][0]["status"] == "no_alignment"
    assert report["summary"]["alignment_failures"] == 1
    assert report["summary"]["score_disagreements"] == 0


def test_empty_reference_is_not_reported_as_a_genomic_placement(tmp_path):
    root = make_collection(tmp_path)
    (root / "raw/graphs/custom.gfa").write_text(
        "S\t1\tA\nS\t2\tC\nS\t3\tGT\nL\t1\t+\t2\t+\t0M\nL\t1\t+\t3\t+\t0M\n")
    (root / "raw/reads/short_match/custom_reads.fa").write_text(">1\nACACACACAC\n")
    record = {"name": "hash", "sequence": "ACACACACAC", "path": {"mapping": [
        {"position": {"node_id": "501"}, "edit": [{"from_length": 1, "to_length": 1}]},
        {"position": {"node_id": "502"}, "edit": [{"from_length": 1, "to_length": 1},
                                                    {"to_length": 8, "sequence": "ACACACAC"}]},
    ]}}
    (root / "raw/annotations/short_match/custom_reads.json").write_text(json.dumps([record]))
    report = ggbs.run_dataset_validation(root, "custom", tmp_path / "empty", algorithm="banded", band_width=0, flank=0)
    row = report["alignments"][0]
    assert row["status"] == "ok" and row["score"] == 10
    assert row["coordinates"] == [] and row["operations"] == "I" * 10
    assert row["empty_reference_alignment"] is True
    assert row["graph_position_recovered"] is False
    assert row["optimal_score_agreement"] is False
    assert row["start_recovered"] is False
    assert report["summary"]["empty_reference_alignments"] == 1
    assert report["summary"]["coordinate_paths_recovered"] == 0


@pytest.mark.parametrize("kwargs,error", [({"algorithm": "combined"}, "Algorithm"), ({"band_width": -1}, "Band width")])
def test_invalid_algorithm_configuration_fails_before_loading(tmp_path, kwargs, error):
    with pytest.raises(ValueError, match=error):
        ggbs.run_dataset_validation(tmp_path / "missing", "custom", tmp_path / "out", **kwargs)
    assert not (tmp_path / "out").exists()


def test_real_ebola_same_regions_full_and_narrow_bands(tmp_path):
    root = Path(__file__).resolve().parents[1] / "data"
    if not list(root.glob("**/graphs/ebola.gfa")):
        pytest.skip("External GGBS collection is not installed")
    reports = {}
    for name, kwargs in (("exact", {}), ("full", {"algorithm": "banded", "band_width": 100}),
                         ("narrow", {"algorithm": "banded", "band_width": 0})):
        reports[name] = ggbs.run_dataset_validation(root, "ebola", tmp_path / name,
                                                    read_ids=["1", "2", "98", "34"], **kwargs)
    assert region_contents(tmp_path / "exact/regions") == region_contents(tmp_path / "full/regions")
    assert region_contents(tmp_path / "exact/regions") == region_contents(tmp_path / "narrow/regions")
    for i in range(3):
        exact, full, narrow = (reports[name]["alignments"][i] for name in ("exact", "full", "narrow"))
        assert exact["score"] == full["score"] == full["exact_score"] == narrow["exact_score"] == 0
        assert exact["coordinates"] == full["coordinates"]
        assert full["coordinate_path_recovered"] is True
        assert full["optimal_score_agreement"] is True
        assert narrow["score"] > 0 and narrow["optimal_score_agreement"] is False
        assert narrow["optimality_guaranteed"] is False
    for report in reports.values():
        skipped = report["alignments"][3]
        assert skipped["status"] == "annotation_incompatible"
        assert skipped["exact_score"] is None and skipped["optimal_score_agreement"] is None
        assert skipped["candidate_alignments"] == []
        assert report["summary"]["score_comparisons"] == 3


def test_blind_banded_discovery_is_independent_of_annotation_audit(tmp_path, monkeypatch):
    root = make_collection(tmp_path)
    settings = {"workload": "blind", "algorithm": "banded", "band_width": 2, "k": 3}
    original = ggbs.run_dataset_validation(root, "custom", tmp_path / "original", **settings)
    # Deliberately provide no valid truth coordinates. Blind discovery must
    # still use the read and reference, and must not skip this read.
    monkeypatch.setattr(ggbs, "audit_annotation", lambda *args: {
        "valid": False, "sequence_matches": False, "issues": ["test_invalid_truth"],
        "coordinates": [], "spans": [],
    })
    changed = ggbs.run_dataset_validation(root, "custom", tmp_path / "changed", **settings)
    left, right = original["alignments"][0], changed["alignments"][0]
    assert left["annotation_valid"] is True and right["annotation_valid"] is False
    for key in ("candidate_selection", "status", "score", "operations", "coordinates"):
        assert left[key] == right[key]
    for first, second in zip(left["candidate_alignments"], right["candidate_alignments"]):
        # Independent runs have different measured times and allocation peaks.
        stable = lambda c: {k: v for k, v in c.items() if not k.endswith(("_s", "_kib"))}
        assert stable(first) == stable(second)
    assert right["status"] == "ok" and right["score"] == 0
    assert right["alignment_metadata"]["band_restricted"] is True
    assert region_contents(tmp_path / "original/regions") == region_contents(tmp_path / "changed/regions")


def test_real_ebola_blind_kmer_banded_pipeline(tmp_path, monkeypatch):
    root = Path(__file__).resolve().parents[1] / "data"
    if not list(root.glob("**/graphs/ebola.gfa")):
        pytest.skip("External GGBS collection is not installed")
    banded_calls, exact_calls = [], []
    original_banded, original_exact = ggbs.align_banded, ggbs.align_dp

    def banded(graph, read, **kwargs):
        assert kwargs == {"width": 32, "mode": ggbs.LOCAL_MODE}
        banded_calls.append((graph, read))
        return original_banded(graph, read, **kwargs)

    def exact(graph, read, **kwargs):
        assert kwargs == {"mode": ggbs.LOCAL_MODE}
        exact_calls.append((graph, read))
        return original_exact(graph, read, **kwargs)

    monkeypatch.setattr(ggbs, "align_banded", banded)
    monkeypatch.setattr(ggbs, "align_dp", exact)
    read_ids = ["1", "2", "3", "4", "5", "98"]
    report = ggbs.run_dataset_validation(root, "ebola", tmp_path / "blind_banded", workload="blind",
                                         algorithm="banded", band_width=32, k=15, read_ids=read_ids)
    assert report["workload"] == "blind_candidate_mapping"
    assert report["index"]["occurrences"] > 0 and report["index"]["truncated"] is False
    assert len(banded_calls) == len(exact_calls) == 2 * sum(len(r["candidate_alignments"]) for r in report["alignments"])
    for (band_graph, band_read), (exact_graph, exact_read) in zip(banded_calls, exact_calls):
        assert band_graph is exact_graph and band_read is exact_read
    assert [r["read_id"] for r in report["alignments"]] == read_ids
    for row in report["alignments"]:
        assert row["annotation_valid"] is True
        assert row["candidate_selection"]["seed_hits"] > 0
        assert row["candidate_selection"]["selected_candidates"] == len(row["candidate_alignments"])
        assert row["status"] == "ok" and row["score"] == row["exact_score"] == 0
        assert row["start_recovered"] is True and row["coordinate_path_recovered"] is True
        assert row["empty_reference_alignment"] is False
        assert row["alignment_metadata"]["band_restricted"] is True
        assert row["optimality_guaranteed"] is False
        for candidate in row["candidate_alignments"]:
            assert candidate["optimal_score_agreement"] is True
            assert candidate["dp_states"] < candidate["graph_vertices"] * 101
    spanning = report["alignments"][-1]
    assert len(spanning["annotation_spans"]) > 1
    assert {p["segment"] for p in spanning["coordinates"]} == {"4", "6"}
    assert report["summary"]["optimal_score_agreements"] == 6
    assert report["summary"]["coordinate_paths_recovered"] == 6


@pytest.mark.parametrize("algorithm", ["exact", "banded"])
def test_measurement_passes_boundaries_and_returned_state_counts(tmp_path, monkeypatch, algorithm):
    root = make_collection(tmp_path)
    clock = [0.0]
    calls = []
    original_exact, original_banded = ggbs.align_dp, ggbs.align_banded
    original_validate = ggbs.validate_result
    monkeypatch.setattr(ggbs.time, "perf_counter", lambda: clock[0])

    def wrap(name, aligner, seconds, states):
        def measured(graph, read, **kwargs):
            traced = ggbs.tracemalloc.is_tracing()
            calls.append((name, traced, graph, read))
            result = aligner(graph, read, **kwargs)
            clock[0] += 100 if traced else seconds
            # Deliberately unlike the full-grid formula: reporting must use
            # the actual returned runtime result, not derive or sum replays.
            result.dp_states = states if not traced else 999
            return result
        return measured

    def validate(graph, read, result):
        assert not ggbs.tracemalloc.is_tracing()
        clock[0] += 1000  # Must not contaminate either alignment timer.
        return original_validate(graph, read, result)

    monkeypatch.setattr(ggbs, "align_dp", wrap("exact", original_exact, 5, 29))
    monkeypatch.setattr(ggbs, "align_banded", wrap("banded", original_banded, 3, 17))
    monkeypatch.setattr(ggbs, "validate_result", validate)
    report = ggbs.run_dataset_validation(root, "custom", tmp_path / "measured", algorithm=algorithm, band_width=4)
    row = report["alignments"][0]
    candidate = row["candidate_alignments"][0]
    expected_calls = [("banded", False), ("exact", False), ("banded", True), ("exact", True)] if algorithm == "banded" else [("exact", False), ("exact", True)]
    assert [(name, traced) for name, traced, _, _ in calls] == expected_calls
    assert all(graph is calls[0][2] and read is calls[0][3] for _, _, graph, read in calls)
    for record in (row, candidate):
        assert record["alignment_s"] == (3 if algorithm == "banded" else 5)
        assert record["exact_alignment_s"] == 5
        assert record["exact_verification_s"] == (5 if algorithm == "banded" else 0)
        assert record["dp_states"] == (17 if algorithm == "banded" else 29)
        assert record["exact_dp_states"] == 29
        assert record["peak_alignment_python_kib"] >= 0
        assert record["exact_peak_alignment_python_kib"] >= 0
        if algorithm == "exact":
            assert record["peak_alignment_python_kib"] == record["exact_peak_alignment_python_kib"]
    assert row["alignment_s"] == sum(c["alignment_s"] for c in row["candidate_alignments"])
    assert row["exact_dp_states"] == sum(c["exact_dp_states"] for c in row["candidate_alignments"])
    assert row["score"] == row["exact_score"] == 0 and row["coordinate_path_recovered"] is True
    assert report["schema_version"] == 2
    assert not ggbs.tracemalloc.is_tracing()


def test_memory_replay_cleans_up_on_exception():
    def fail():
        assert ggbs.tracemalloc.is_tracing()
        raise ValueError("memory replay failed")
    with pytest.raises(ValueError, match="memory replay failed"):
        ggbs._alignment_memory_kib(fail)
    assert not ggbs.tracemalloc.is_tracing()


def test_external_tracing_is_not_silently_stopped(tmp_path):
    ggbs.tracemalloc.start()
    try:
        with pytest.raises(RuntimeError, match="disabled on entry"):
            ggbs.run_dataset_validation(tmp_path, "custom", tmp_path / "unused")
        assert ggbs.tracemalloc.is_tracing()
    finally:
        ggbs.tracemalloc.stop()
