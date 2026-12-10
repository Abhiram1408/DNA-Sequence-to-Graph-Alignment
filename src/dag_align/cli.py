"""Local experiment CLI: generate, align, benchmark."""
from __future__ import annotations
import argparse
import json
import time
from pathlib import Path
from dataclasses import asdict
from dag_align.algorithms.dp import validate_result
from dag_align.models import AlignmentResult
from dag_align.orchestration import ALGORITHMS, AlignmentController
from dag_align.preprocessing.gfa import read_gfa
from dag_align.preprocessing.sequence_io import read_sequences
from dag_align.preprocessing.synthetic import SyntheticConfig, write_synthetic_dataset
from dag_align.evaluation.benchmark import run_benchmark


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="dag-align", description="CS501 DNA sequence-to-DAG alignment experiments")
    subs = parser.add_subparsers(dest="command", required=True)
    profile_bench = subs.add_parser("benchmark-profile", help="Benchmark four local-region configurations on fixed profile datasets")
    profile_bench.add_argument("--dataset", type=Path, required=True)
    profile_bench.add_argument("--output", type=Path, required=True)
    for option, default in (("reads-per-category", 20), ("repeats", 3), ("k", 15),
                            ("width", 32), ("max-candidates", 4), ("max-hits", 20000),
                            ("max-index-occurrences", 250000), ("flank", 10),
                            ("extra-bases", 20), ("max-vertices", 50000)):
        profile_bench.add_argument("--" + option, type=int, default=default)
    profile_bench.add_argument("--no-memory", action="store_true", help="Disable separate traced alignment replay")
    inventory = subs.add_parser("ggbs-inventory", help="Discover and validate all graph/read/annotation groups")
    inventory.add_argument("--root", type=Path, default=Path("data"))
    inventory.add_argument("--output", type=Path, required=True)
    validate = subs.add_parser("ggbs-validate", help="Run exact or banded DP on oracle or blind candidate regions")
    validate.add_argument("--root", type=Path, default=Path("data"))
    validate.add_argument("--dataset", required=True)
    validate.add_argument("--condition", default="short_match")
    validate.add_argument("--workload", choices=("oracle", "blind"), default="oracle")
    validate.add_argument("--algorithm", choices=("exact", "banded"), default="exact")
    validate.add_argument("--band-width", type=int, default=16,
                          help="Banded DP radius; >= query length is unrestricted (ignored for exact)")
    validate.add_argument("--limit", type=int, default=10)
    validate.add_argument("--read-ids", help="Comma-separated explicit FASTA IDs; overrides --limit")
    validate.add_argument("--node-map", type=Path, help="Explicit JSON annotation-node to GFA-segment mapping")
    validate.add_argument("--flank", type=int, default=10)
    validate.add_argument("--extra-bases", type=int, default=20)
    validate.add_argument("--k", type=int, default=15)
    validate.add_argument("--max-candidates", type=int, default=4)
    validate.add_argument("--max-vertices", type=int, default=50000)
    validate.add_argument("--max-index-occurrences", type=int, default=250000)
    validate.add_argument("--profile-index-memory", action="store_true",
                          help="Profile index allocations with a separate additional construction")
    validate.add_argument("--index-mode", choices=("full", "batch_filtered"), default="full",
                          help="Blind indexing: retain all seeds or only selected-read batch seeds")
    validate.add_argument("--output", type=Path, required=True)
    gen = subs.add_parser("generate", help="Generate a reproducible synthetic reference DAG and reads")
    gen.add_argument("--config", type=Path, help="JSON configuration for SyntheticConfig")
    gen.add_argument("--output", type=Path, required=True)
    gen.add_argument("--reference-length", type=int)
    gen.add_argument("--variation-sites", type=int)
    gen.add_argument("--num-reads", type=int)
    gen.add_argument("--error-rate", type=float)
    gen.add_argument("--seed", type=int)

    profile = subs.add_parser("generate-profile", help="Generate and validate a GGBS-inspired segment DAG")
    profile.add_argument("--family", required=True,
                         choices=("ebola", "c490", "ecoli_k12", "mhc_57", "sars_cov2", "yeast"))
    profile.add_argument("--config", type=Path, help="JSON ProfileConfig overrides")
    profile.add_argument("--segments", type=int)
    profile.add_argument("--total-bases", type=int)
    profile.add_argument("--num-reads", type=int)
    profile.add_argument("--seed", type=int)
    profile.add_argument("--output", type=Path, required=True)

    align = subs.add_parser("align", help="Align reads to a graph using one chosen algorithm")
    benchmark = subs.add_parser("benchmark", help="Benchmark all four algorithms with exact-score validation")
    for cmd in (align, benchmark):
        cmd.add_argument("--graph", type=Path, required=True, help="GFA graph, supported subset")
        cmd.add_argument("--reads", type=Path, required=True, help="FASTA or FASTQ")
        cmd.add_argument("--k", type=int, default=6)
        cmd.add_argument("--band-width", type=int, default=16)
        cmd.add_argument("--max-candidates", type=int, default=24)
        cmd.add_argument("--max-index-occurrences", type=int, default=250000)
    align.add_argument("--algorithm", choices=ALGORITHMS, default="baseline")
    align.add_argument("--fallback-full", action="store_true", help="Fallback to full DP when seeded candidate is missing/incomplete")
    align.add_argument("--output", type=Path, help="Write JSON results instead of printing all alignments")
    benchmark.add_argument("--truth", type=Path, help="Optional synthetic truth.json with generating vertex paths")
    benchmark.add_argument("--repeats", type=int, default=3)
    benchmark.add_argument("--output", type=Path, required=True)
    benchmark.add_argument("--no-plots", action="store_true")
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.command == "benchmark-profile":
        from dag_align.evaluation.profile_benchmark import run_profile_benchmark
        options = vars(args).copy()
        options.pop("command")
        options["profile_memory"] = not options.pop("no_memory")
        print(json.dumps(run_profile_benchmark(**options), indent=2))
        return 0
    if args.command == "generate-profile":
        from dag_align.preprocessing.profile_synthetic import ProfileConfig, write_profile_dataset
        try:
            options = json.loads(args.config.read_text()) if args.config else {}
            options["family"] = args.family
            for key in ("segments", "total_bases", "num_reads", "seed"):
                if getattr(args, key) is not None:
                    options[key] = getattr(args, key)
            report = write_profile_dataset(args.output, ProfileConfig(**options))
        except (ValueError, TypeError) as exc:
            parser.error(str(exc))
        print(json.dumps({"output": str(args.output), **report["statistics"]}, indent=2))
        return 0
    if args.command == "ggbs-inventory":
        from dag_align.preprocessing.collection import write_inventory
        try:
            report = write_inventory(args.root, args.output)
        except ValueError as exc:
            parser.error(str(exc))
        print(json.dumps({"output": str(args.output), "datasets": [d["dataset_id"] for d in report["datasets"]],
                          "unmatched_files": report["unmatched_files"]}, indent=2))
        return 0
    if args.command == "ggbs-validate":
        from dag_align.evaluation.ggbs import run_dataset_validation
        try:
            report = run_dataset_validation(
                args.root, args.dataset, args.output, condition=args.condition,
                workload=args.workload, limit=args.limit,
                algorithm=args.algorithm, band_width=args.band_width,
                read_ids=args.read_ids.split(",") if args.read_ids else None,
                node_map=json.loads(args.node_map.read_text()) if args.node_map else None,
                flank=args.flank, extra_bases=args.extra_bases, k=args.k,
                max_candidates=args.max_candidates, max_vertices=args.max_vertices,
                max_index_occurrences=args.max_index_occurrences, index_mode=args.index_mode,
                profile_index_memory=args.profile_index_memory,
            )
        except ValueError as exc:
            parser.error(str(exc))
        print(json.dumps({"output": str(args.output), "algorithm": report["algorithm"], "index": report["index"], **report["summary"]}, indent=2))
        return 0
    if args.command == "generate":
        params = json.loads(args.config.read_text(encoding="utf-8")) if args.config else {}
        for option in ("reference_length", "variation_sites", "num_reads", "error_rate", "seed"):
            if getattr(args, option) is not None:
                params[option] = getattr(args, option)
        config = SyntheticConfig(**params)
        files = write_synthetic_dataset(args.output, config)
        print(json.dumps({"files": files, "settings": asdict(config)}, indent=2))
        return 0

    graph = read_gfa(args.graph)
    reads = read_sequences(args.reads)
    if not reads:
        parser.error("Read file contains no sequences")
    if args.command == "benchmark":
        truth = json.loads(args.truth.read_text(encoding="utf-8")) if args.truth else None
        summary = run_benchmark(
            graph, reads, args.output,
            repeats=args.repeats,
            k=args.k,
            width=args.band_width,
            max_candidates=args.max_candidates,
            max_index_occurrences=args.max_index_occurrences,
            truth=truth,
            plots=not args.no_plots,
        )
        print(json.dumps({"output": str(args.output), "index": summary["index"], "summary": summary["summary"]}, indent=2))
        return 0

    controller = AlignmentController(
        graph, k=args.k, width=args.band_width,
        max_candidates=args.max_candidates,
        max_index_occurrences=args.max_index_occurrences,
        fallback_full=args.fallback_full,
    )
    if args.algorithm in ("kmer", "combined"):
        controller.ensure_index()
    rows = []
    for read in reads:
        start = time.perf_counter()
        result = controller.align(read, args.algorithm)
        elapsed_ms = (time.perf_counter() - start) * 1000
        if result.status == "ok" and not validate_result(graph, read, result):
            raise RuntimeError("Aligner returned invalid result for " + read.read_id)
        rows.append({**result.to_dict(), "time_ms": round(elapsed_ms, 5)})
    payload = {"graph": graph.graph_stats(), "reads": len(reads), "algorithm": args.algorithm,
               "index_build_s": controller.index_construction_s, "alignments": rows}
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
        print(json.dumps({"written": str(args.output), "reads": len(reads), "algorithm": args.algorithm}, indent=2))
    else:
        print(json.dumps(payload, indent=2))
    return 0
