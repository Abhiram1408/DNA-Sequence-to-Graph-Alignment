"""Reproducible oracle-region and blind-candidate GGBS baseline experiments.

Annotation audits run outside mapping and timed alignment. These are distinct
workloads and their timings must not be compared as an optimization speedup.
"""
from __future__ import annotations

from collections import Counter
import json
from pathlib import Path
import time
import tracemalloc

from dag_align.algorithms.dp import align_dp, validate_result
from dag_align.algorithms.banded import align_banded
from dag_align.indexing.reference import ReferenceKmerIndex
from dag_align.preprocessing.annotations import (
    associate_reads, association_summary, audit_annotation, infer_node_map, load_annotations,
)
from dag_align.preprocessing.collection import discover_collection, fingerprint, protect_sources
from dag_align.preprocessing.reference import Position, ReferenceTraversal, extract_region, read_raw_gfa
from dag_align.preprocessing.sequence_io import read_sequences

from .prepared_index import PreparedReferenceIndex, prepare_reference_index

LOCAL_MODE = "query_global_graph_local"


def _time_alignment(align):
    """Time the complete aligner, including traceback, without allocation tracing."""
    if tracemalloc.is_tracing():
        raise RuntimeError("Alignment runtime measurement requires tracemalloc to be disabled")
    started = time.perf_counter()
    result = align()
    elapsed = time.perf_counter() - started
    return result, elapsed


def _alignment_memory_kib(align):
    """Independent replay; retain its result through the peak read, then discard it."""
    if tracemalloc.is_tracing():
        raise RuntimeError("Alignment memory measurement requires a fresh tracing session")
    tracemalloc.start()
    try:
        result = align()
        _, peak = tracemalloc.get_traced_memory()
        return peak / 1024
    finally:
        tracemalloc.stop()


def run_dataset_validation(root: str | Path, dataset_id: str, output: str | Path, *,
                           condition: str = "short_match", workload: str = "oracle",
                           limit: int = 10, read_ids: list[str] | None = None,
                           node_map: dict[str, str] | None = None, flank: int = 10,
                           extra_bases: int = 20, k: int = 15,
                           max_candidates: int = 4, max_vertices: int = 50000,
                           max_index_occurrences: int = 250000,
                           algorithm: str = "exact", band_width: int = 16,
                           index_mode: str = "full", profile_index_memory: bool = False,
                           prepared_index: PreparedReferenceIndex | None = None) -> dict:
    """Validate the selected algorithm on unchanged extracted candidate DAGs.

    Banded runs also evaluate exact DP on every same region, outside measured
    alignment time/memory. Per-region comparisons and best-over-candidates
    comparisons are both reported. Each aligner has an untraced runtime pass
    and a separate traced memory replay. Only runtime-pass results are reported.
    For process-local reuse, pass a prepare_reference_index() result as
    prepared_index with matching k/index_mode/max_index_occurrences. Preparation
    costs are reported once conceptually under index.shared_preparation; each
    reuse call reports zero index construction time and performs no memory replay.
    """
    if workload not in ("oracle", "blind") or limit < 1 or flank < 0 or extra_bases < 0:
        raise ValueError("Invalid workload, limit, or extraction parameters")
    if algorithm not in ("exact", "banded"):
        raise ValueError("Algorithm must be exact or banded")
    if index_mode not in ("full", "batch_filtered"):
        raise ValueError("Index mode must be full or batch_filtered")
    if band_width < 0:
        raise ValueError("Band width must be nonnegative")
    if tracemalloc.is_tracing():
        raise RuntimeError("GGBS runtime measurement requires tracemalloc to be disabled on entry")
    if prepared_index is not None:
        if workload != "blind":
            raise ValueError("Prepared indexes require blind validation")
        if profile_index_memory:
            raise ValueError("Profile shared index memory during preparation, not reuse")
    collection = discover_collection(root)
    output = protect_sources(output, collection.sources())
    if dataset_id not in collection.datasets:
        raise ValueError(f"Unknown dataset {dataset_id}; available: {sorted(collection.datasets)}")
    dataset = collection.datasets[dataset_id]
    read_set = next((r for r in dataset.read_sets if r.condition == condition), None)
    if read_set is None:
        raise ValueError(f"No read set {dataset_id}/{condition}")
    source_fingerprints = {str(p.relative_to(collection.root)): fingerprint(p)
                           for p in (dataset.graph, read_set.reads, read_set.annotations) if p}
    reference = prepared_index.reference if prepared_index is not None else read_raw_gfa(dataset.graph)
    traversal = prepared_index.index.traversal if prepared_index is not None else ReferenceTraversal(reference)
    reads = read_sequences(read_set.reads)
    if not reads:
        raise ValueError("No reads")
    # Selection is by user ID or file order, never annotation validity in blind runs.
    if read_ids:
        lookup = {r.read_id: i for i, r in enumerate(reads)}
        if missing := set(read_ids) - lookup.keys():
            raise ValueError(f"Unknown read IDs: {sorted(missing)}")
        selected = list(dict.fromkeys(lookup[r] for r in read_ids))
    else:
        selected = list(range(min(limit, len(reads))))

    if prepared_index is not None:
        prepared_index.validate(
            source_fingerprints[str(dataset.graph.relative_to(collection.root))],
            k=k, mode=index_mode, max_occurrences=max_index_occurrences,
            sequences=(reads[i].sequence for i in selected))

    pairs = None
    audits = []
    mapping_error = None
    if read_set.annotations:
        pairs = associate_reads(reads, load_annotations(read_set.annotations))
        try:
            node_map = node_map if node_map is not None else infer_node_map(reference, pairs)
            audits = [audit_annotation(reference, p, node_map) for p in pairs]
        except ValueError as exc:
            mapping_error = str(exc)
    if workload == "oracle" and (not pairs or not audits):
        raise ValueError("Oracle validation needs compatible annotations and node mapping: " + str(mapping_error))

    output.mkdir(parents=True, exist_ok=True)
    index = prepared_index.index if prepared_index is not None else None
    index_seconds = 0.0
    index_peak = None
    if workload == "blind" and prepared_index is None:
        def build_index():
            # Recreate the batch iterator for each independent construction.
            return ReferenceKmerIndex(
                traversal, k, max_index_occurrences,
                batch_sequences=(reads[i].sequence for i in selected)
                if index_mode == "batch_filtered" else None)

        start = time.perf_counter()
        index = build_index()
        index_seconds = time.perf_counter() - start
        if profile_index_memory:
            tracemalloc.start()
            try:
                memory_index = build_index()
                _, index_peak = tracemalloc.get_traced_memory()
                del memory_index  # Discovery always uses the untraced-pass index.
            finally:
                tracemalloc.stop()
    rows = []
    for i in selected:
        read = reads[i]
        audit = audits[i] if audits else None
        row = {"read_id": read.read_id, "association_id": f"record_{i + 1:06d}",
               "algorithm": algorithm, "exact_score": None,
               "score_difference": None, "optimal_score_agreement": None,
               "candidate_alignments": [],
               "annotation_name": pairs[i].annotation["name"] if pairs else None,
               "annotation_valid": audit["valid"] if audit else None,
               "annotation_issues": audit["issues"] if audit else [],
               "annotation_spans": audit["spans"] if audit else []}
        if workload == "oracle" and not audit["valid"]:
            row.update(status="annotation_incompatible", score=None)
            rows.append(row)
            continue
        selection_start = time.perf_counter()
        if workload == "oracle":
            anchors = [audit["coordinates"][0]]
            row["candidate_selection"] = {"method": "oracle_annotation_start"}
        else:
            anchors, row["candidate_selection"] = index.candidates(read.sequence, max_candidates)
        row["candidate_selection_s"] = time.perf_counter() - selection_start
        if not anchors:
            row.update(status="no_candidates", score=None)
            rows.append(row)
            continue
        alignments = []
        extraction_seconds = alignment_seconds = 0.0
        verification_seconds = 0.0
        exact_alignment_seconds = 0.0
        peak_kib = exact_peak_kib = 0.0
        states = exact_states = 0
        for candidate_number, anchor in enumerate(anchors):
            started = time.perf_counter()
            starts = traversal.upstream_starts(anchor, flank)
            region = extract_region(traversal, starts, len(read.sequence) + 2 * flank + extra_bases, max_vertices)
            region.metadata.update({"dataset_id": dataset_id, "condition": condition,
                                    "read_id": read.read_id, "association_id": row["association_id"],
                                    "candidate": candidate_number, "workload": workload,
                                    "source_graph": str(dataset.graph.relative_to(collection.root)),
                                    "source_graph_sha256": source_fingerprints[str(dataset.graph.relative_to(collection.root))]["sha256"]})
            extraction_seconds += time.perf_counter() - started
            def run_exact():
                return align_dp(region.graph, read, mode=LOCAL_MODE)

            def run_selected():
                return (align_banded(region.graph, read, width=band_width, mode=LOCAL_MODE)
                        if algorithm == "banded" else run_exact())

            # Finish both runtime passes before starting either memory replay.
            result, alignment_s = _time_alignment(run_selected)
            if algorithm == "banded":
                exact, exact_alignment_s = _time_alignment(run_exact)
                verification_s = exact_alignment_s
            else:
                exact, exact_alignment_s = result, alignment_s
                verification_s = 0.0  # No additional verification alignment.
            if result.status == "ok" and not validate_result(region.graph, read, result):
                raise AssertionError("Invalid local DP traceback")
            if algorithm == "banded":
                if not validate_result(region.graph, read, exact):
                    raise AssertionError("Invalid exact reference traceback")
            if result.status == "ok" and result.score < exact.score:
                raise AssertionError("Restricted DP score is better than exact DP on the same region")
            memory_kib = _alignment_memory_kib(run_selected)
            exact_memory_kib = _alignment_memory_kib(run_exact) if algorithm == "banded" else memory_kib
            alignment_seconds += alignment_s
            exact_alignment_seconds += exact_alignment_s
            verification_seconds += verification_s
            peak_kib = max(peak_kib, memory_kib)
            exact_peak_kib = max(exact_peak_kib, exact_memory_kib)
            states += result.dp_states
            exact_states += exact.dp_states
            row["candidate_alignments"].append({
                "candidate": candidate_number, "status": result.status, "score": result.score,
                "exact_score": exact.score,
                "score_difference": result.score - exact.score if result.status == "ok" else None,
                "optimal_score_agreement": result.status == "ok" and result.score == exact.score,
                "dp_states": result.dp_states, "exact_dp_states": exact.dp_states,
                "alignment_s": alignment_s, "exact_alignment_s": exact_alignment_s,
                "exact_verification_s": verification_s,
                "peak_alignment_python_kib": memory_kib,
                "exact_peak_alignment_python_kib": exact_memory_kib,
                "graph_vertices": region.graph.vertex_count,
                "graph_edges": region.graph.edge_count,
                "empty_reference_alignment": result.status == "ok" and not result.path,
                "alignment_metadata": dict(result.metadata),
            })
            if result.status == "ok":
                positions = [Position(c["segment"], c["offset"], c["orientation"]) for c in region.recover(result.path)]
                alignments.append((result, positions, region, candidate_number))
            region.write(output / "regions" / f"record_{i + 1:06d}" / f"candidate_{candidate_number}")
        exact_score = min(c["exact_score"] for c in row["candidate_alignments"])
        row.update({"exact_score": exact_score, "dp_states": states, "exact_dp_states": exact_states,
                    "alignment_s": alignment_seconds, "exact_verification_s": verification_seconds,
                    "exact_alignment_s": exact_alignment_seconds,
                    "region_extraction_s": extraction_seconds, "peak_alignment_python_kib": peak_kib,
                    "exact_peak_alignment_python_kib": exact_peak_kib})
        if not alignments:
            row.update(status="no_alignment", score=None, optimal_score_agreement=False,
                       optimality_guaranteed=False)
            rows.append(row)
            continue
        result, positions, region, candidate_number = min(alignments, key=lambda item: item[0].score)
        observed_optimal_paths = {tuple(p) for r, p, _, _ in alignments if r.score == result.score}
        row.update({
            "status": result.status, "score": result.score, "operations": "".join(result.operations),
            "coordinates": region.recover(result.path), "best_candidate": candidate_number,
            "score_difference": result.score - exact_score,
            "optimal_score_agreement": result.score == exact_score,
            "selected_region_exact_score": row["candidate_alignments"][candidate_number]["exact_score"],
            "alignment_metadata": dict(result.metadata),
            "empty_reference_alignment": not result.path,
            "graph_position_recovered": bool(result.path),
            "start_recovered": bool(positions and positions[0] == audit["coordinates"][0]) if audit and audit["valid"] else None,
            "coordinate_path_recovered": positions == audit["coordinates"] if audit and audit["valid"] else None,
            "observed_optimal_coordinate_paths": len(observed_optimal_paths),
            "ambiguity_status": "multiple_observed" if len(observed_optimal_paths) > 1 else "not_exhaustively_enumerated",
            "optimality_scope": result.metadata["optimality_scope"],
            "optimality_guaranteed": all(c["status"] == "ok" and c["alignment_metadata"]["optimality_scope"] == "selected_dag"
                                         for c in row["candidate_alignments"]),
            "candidate_search_heuristic": workload == "blind",
        })
        rows.append(row)
    invalid = [{"read_id": p.read.read_id, "association_id": p.association_id, "issues": a["issues"], "spans": a["spans"]}
               for p, a in zip(pairs or [], audits) if not a["valid"]]
    for path, original in source_fingerprints.items():
        if fingerprint(collection.root / path) != original:
            raise RuntimeError(f"Source file changed during validation: {path}")
    report = {
        "schema_version": 2, "dataset_id": dataset_id, "condition": condition,
        "algorithm": algorithm,
        "workload": "oracle_region_validation" if workload == "oracle" else "blind_candidate_mapping",
        "parameters": {"flank": flank, "extra_bases": extra_bases, "k": k,
                       "algorithm": algorithm, "band_width": band_width if algorithm == "banded" else None,
                       "max_candidates": max_candidates, "max_vertices": max_vertices,
                       "max_index_occurrences": max_index_occurrences, "index_mode": index_mode, "profile_index_memory": profile_index_memory, "selected_read_ids": [reads[i].read_id for i in selected]},
        "sources": source_fingerprints,
        "graph": reference.inspect(), "association": association_summary(pairs) if pairs else None,
        "node_map": node_map, "node_map_error": mapping_error,
        "annotation_audit": {"checked": len(audits), "valid": sum(a["valid"] for a in audits),
                             "sequence_matches": sum(a["sequence_matches"] for a in audits), "invalid": invalid},
        "index": {"measurement_version": 2,
                  "reused": prepared_index is not None,
                  "shared_preparation": {
                      "construction_s": prepared_index.construction_s,
                      "construction_tracemalloc_enabled": False,
                      "peak_python_kib": prepared_index.peak_python_kib,
                      "memory_measured": prepared_index.peak_python_kib is not None,
                      "cost_scope": "shared_once_not_per_validation",
                  } if prepared_index is not None else None,
                  "construction_s": index_seconds,
                  "construction_tracemalloc_enabled": False if index else None,
                  "peak_python_kib": index_peak / 1024 if index_peak is not None else None,
                  "memory_measured": index_peak is not None,
                  "memory_measurement": "separate_tracemalloc_construction" if index_peak is not None else "not_measured",
                  "occurrences": index.count if index else None, "truncated": index.truncated if index else None,
                  "mode": index.mode if index else None,
                  "scan_complete": index.scan_complete if index else None,
                  "limit_reason": index.limit_reason if index else None,
                  "starts_scanned": index.starts_scanned if index else None,
                  "walks_enumerated": index.walks_enumerated if index else None,
                  "batch_distinct_kmers": len(index.query_codes) if index and index.query_codes is not None else None},
        "summary": {"selected_reads": len(rows), "statuses": dict(Counter(r["status"] for r in rows)),
                    "zero_edit_reads": sum(r.get("score") == 0 for r in rows),
                    "coordinate_paths_recovered": sum(r.get("coordinate_path_recovered") is True for r in rows),
                    "score_comparisons": sum(r["optimal_score_agreement"] is not None for r in rows),
                    "optimal_score_agreements": sum(r["optimal_score_agreement"] is True for r in rows),
                    "score_disagreements": sum(r["optimal_score_agreement"] is False and r["status"] == "ok" for r in rows),
                    "alignment_failures": sum(r["status"] == "no_alignment" for r in rows),
                    "empty_reference_alignments": sum(r.get("empty_reference_alignment") is True for r in rows)},
        "comparison_note": "Each candidate is compared with exact DP on that same DAG. Per-read exact_score is the minimum exact score over the identical candidate set; skipped reads have null comparisons. Optimality guarantees refer only to the selected DAG regions, not the original reference graph. Empty reference alignments are valid all-insertion transcripts, not genomic placements.",
        "measurement_note": "alignment_s and exact_alignment_s time complete aligner calls, including traceback and band planning where applicable, with tracemalloc disabled. Validation, annotation auditing, and artifact writing are excluded. Memory peaks use separate fresh tracemalloc replays on the identical region; they measure Python allocations, not RSS, and replay work is excluded from runtime and DP-state totals. Per-read times/states sum candidates; memory peaks take the maximum candidate peak. exact_verification_s aliases exact_alignment_s for banded runs (do not add them), and is zero for exact runs, which reuse their own result and memory measurement. For reused indexes, construction_s is zero for this call and shared_preparation records the one-time preparation cost; reuse does not profile memory again. Index measurement_version=2 construction_s is untraced and excludes the optional separate memory construction. peak_python_kib is fresh traced Python allocations from that replay, not RSS or total reference memory; null means not measured. Index runtime is not comparable to earlier traced construction timings; candidate selection and region extraction retain separate timers. These version-2 alignment times are not comparable to older traced alignment timings. One traceback per region; ambiguity is not exhaustively enumerated.",
        "alignments": rows,
    }
    (output / "report.json").write_text(json.dumps(report, indent=2) + "\n")
    return report
