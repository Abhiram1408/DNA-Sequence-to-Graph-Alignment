"""Repeated controlled comparison of four alignment configurations.

tracemalloc records traced Python allocations, NOT total process RSS.
Times include the same tracing overhead for every algorithm. Index building
is reported separately, not quietly added to a single per-read timing.
"""
from __future__ import annotations
import csv
import json
import math
import statistics
import time
import tracemalloc
from collections import defaultdict
from pathlib import Path
from dag_align.graph import SequenceDAG
from dag_align.models import SequenceRead
from dag_align.algorithms.dp import validate_result
from dag_align.orchestration import AlignmentController, ALGORITHMS


def _write_csv(path: Path, records: list[dict]) -> None:
    if not records:
        return
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(records[0].keys()))
        writer.writeheader()
        writer.writerows(records)


def run_benchmark(
    graph: SequenceDAG,
    reads: list[SequenceRead],
    output: str | Path,
    *,
    algorithms: tuple[str, ...] = ALGORITHMS,
    repeats: int = 3,
    k: int = 6,
    width: int = 16,
    max_candidates: int = 24,
    max_index_occurrences: int = 250_000,
    truth: dict[str, list[str]] | None = None,
    plots: bool = True,
) -> dict:
    if repeats < 1 or not reads:
        raise ValueError("Need at least one read and one repeat")
    if any(a not in ALGORITHMS for a in algorithms):
        raise ValueError(f"Unknown algorithm in {algorithms!r}")
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    # A separate exact baseline establishes truth even when caller benchmarks
    # only a subset of algorithm variants. Excluded from optimized runtimes.
    from dag_align.algorithms.dp import align_dp
    expected = {}
    for read in reads:
        result = align_dp(graph, read)
        if not validate_result(graph, read, result):
            raise AssertionError(f"Exact baseline failed for {read.read_id}")
        expected[read.read_id] = result.score

    controller = AlignmentController(graph, k=k, width=width,
                                     max_candidates=max_candidates,
                                     max_index_occurrences=max_index_occurrences,
                                     fallback_full=False)
    uses_index = any(a in ("kmer", "combined") for a in algorithms)
    if uses_index:
        controller.ensure_index()
    results: list[dict] = []
    for algo in algorithms:
        for trial in range(1, repeats + 1):
            for read in reads:
                tracemalloc.start()
                start = time.perf_counter()
                result = controller.align(read, algo)
                elapsed_ms = (time.perf_counter() - start) * 1000
                _, peak = tracemalloc.get_traced_memory()
                tracemalloc.stop()
                if result.status == "ok" and not validate_result(graph, read, result):
                    raise AssertionError(f"Invalid returned path/operations: {algo} {read.read_id}")
                known_path = truth.get(read.read_id) if truth else None
                results.append({
                    "algorithm": algo,
                    "trial": trial,
                    "read_id": read.read_id,
                    "read_length": len(read.sequence),
                    "graph_vertices": graph.vertex_count,
                    "graph_edges": graph.edge_count,
                    "score": "" if result.score is None else result.score,
                    "baseline_score": expected[read.read_id],
                    "optimal_score_agreement": int(result.score == expected[read.read_id]),
                    "path_recovered": "" if known_path is None else int(list(result.path) == known_path),
                    "status": result.status,
                    "time_ms": round(elapsed_ms, 5),
                    "peak_python_kib": round(peak / 1024, 3),
                    "dp_states": result.dp_states,
                    "transitions_checked": result.transitions_checked,
                    "candidate_vertices": "" if result.candidate_vertices is None else result.candidate_vertices,
                    "index_truncated": bool(controller._index.truncated) if controller._index else False,
                })

    _write_csv(output / "raw_results.csv", results)
    summaries: list[dict] = []
    by_algorithm: dict[str, list[dict]] = defaultdict(list)
    for row in results:
        by_algorithm[row["algorithm"]].append(row)
    # use the means across reads and trials, including failures, for timing.
    baseline_mean = statistics.mean(r["time_ms"] for r in by_algorithm["baseline"]) if by_algorithm.get("baseline") else None
    for algorithm, rows in by_algorithm.items():
        mean_ms = statistics.mean(r["time_ms"] for r in rows)
        summaries.append({
            "algorithm": algorithm,
            "runs": len(rows),
            "mean_time_ms": round(mean_ms, 5),
            "median_time_ms": round(statistics.median(r["time_ms"] for r in rows), 5),
            "stdev_time_ms": round(statistics.stdev(r["time_ms"] for r in rows), 5) if len(rows) > 1 else 0.0,
            "mean_peak_python_kib": round(statistics.mean(r["peak_python_kib"] for r in rows), 3),
            "mean_dp_states": round(statistics.mean(r["dp_states"] for r in rows), 2),
            "optimal_score_agreement_rate": round(statistics.mean(r["optimal_score_agreement"] for r in rows), 5),
            "path_recovery_rate": (
                round(statistics.mean(int(r["path_recovered"]) for r in rows if r["path_recovered"] != ""), 5)
                if any(r["path_recovered"] != "" for r in rows) else ""
            ),
            "speedup_vs_baseline": round(baseline_mean / mean_ms, 4) if baseline_mean is not None and mean_ms > 0 else "",
        })
    _write_csv(output / "summary.csv", summaries)
    meta = {
        "graph": graph.graph_stats(),
        "reads": len(reads),
        "repeats": repeats,
        "algorithms": list(algorithms),
        "parameters": {"k": k, "band_width": width, "max_candidates": max_candidates, "max_index_occurrences": max_index_occurrences},
        "index": {
            "construction_s": controller.index_construction_s,
            "peak_python_kib": controller.index_peak_python_kib,
            "occurrences": controller._index.count if controller._index else None,
            "distinct_kmers": controller._index.distinct_kmers if controller._index else None,
            "truncated": controller._index.truncated if controller._index else None,
        },
        "measurement_note": "Per-read runtime includes tracemalloc overhead; memory counts traced Python allocation peak, not operating-system RSS. Index construction reported separately. Exact reference-score calculations excluded from all per-read timings.",
        "summary": summaries,
    }
    (output / "summary.json").write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
    if plots:
        try:
            from .plots import plot_summary
            plot_summary(summaries, output)
        except ImportError:
            meta["plot_note"] = "Install project with [plots] extra to generate figures"
    return meta
