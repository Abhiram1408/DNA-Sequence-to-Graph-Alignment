# Fixed-profile four-configuration benchmark

Run from Project:

```sh
.venv/bin/python -m dag_align benchmark-profile \
  --dataset data/synthetic_bench_v1/ebola_5000 \
  --reads-per-category 20 --repeats 3 --k 15 --width 32 \
  --output results/benchmarks_v1/ebola_5000_pilot
```

The output must be new and outside the input directory. The runner independently
validates the saved profile dataset and records SHA-256 hashes of all five files.
Reads are the first N records in each saved FASTA, with category and ID preserved.
Insufficient input reads are a configuration error, never silently subsampled.

Exact and banded direct configurations share source-containing regions. The two
k-mer configurations share blind-discovered regions. Truth is used only for the
direct workload; the batch-filtered index and candidate discovery receive query
sequences, never truth coordinates. All candidates are aligned. The existing
query-global, graph-local algorithms and graph traversal remain unchanged.

One prepared index and one preparation pass per read/workload are reused across
algorithms and repetitions. Limits default to k=15, band=32, four candidates,
20,000 seed hits, 250,000 occurrences, flank=10, extra bases=20, 50,000 region
vertices. Extraction depth is query length + twice flank + extra bases; direct
regions also accommodate source length when deletions shorten the query.

`per_read.csv` preserves every selected request, including failed and skipped
ones. `candidate_alignments.csv` preserves candidate scores, actual DP states,
region fingerprints (labels, edges, coordinates), and same-region exact-score
comparisons. `runs.csv` aggregates each timing repetition; `summary.csv` contains
all four configurations. `benchmark_config.json` records parameters, checksums,
selected IDs, region starting coordinates and fingerprints, discovery diagnostics,
preparation failures, and shared costs. Regions are retained in memory, not
persisted as another graph dataset.

Timing uses perf_counter without tracemalloc. Alignment includes band construction
and traceback, excludes result validation. Extraction includes its existing
internal coordinate validation. Full dataset validation and input hashing are
outside timing. Index construction excludes loading and fingerprinting the GFA.

Alignment totals count every timing repetition. Attributed `pipeline_s` adds the
measured shared discovery/extraction to each read's alignment time, representing
its pipeline workload, although preparation was executed only once. Summary
`total_measured_processing_s` adds preparation only once to that configuration's
alignment total. Neither includes index construction. Do not sum these attributed
costs across algorithms. `actual_unique_measured_processing_s` in the JSON sums
all timed alignment executions, each preparation once, and the single index build.
The index is not charged to per-read rows. Throughput counts completed reads;
latency includes failed/skipped attempts. p95 uses nearest rank.

`memory.csv` is a separate single profiling replay per read/configuration. Its peak
is newly traced Python allocation during alignment, including traceback. It is
not total process RSS and excludes already resident reference/index/region/truth
storage. Summary memory is the maximum of those replay peaks. Replay scores are
compared with timing scores. `--no-memory` writes explicit not-measured rows,
never fabricated zeros. Failed preparation produces no-region memory entries.

These are different computational workloads, not an equivalent whole-reference
search ranking. Width-limited scores may differ from Exact DP and are reported
without fallback. Partial candidate failures mark the read failed even if another
candidate returns a score. A complete-query valid traceback is not proof of global
mapping optimality. Input/index/region identity is rechecked after execution.

Limitations: regions and truth are materialized in memory; a large selected batch
can exhaust memory even when each extraction is within budget. Fixed algorithm
order and three repetitions do not eliminate scheduler/cache effects. Shared
preparation variability is not sampled repeatedly. Memory replay is incremental
allocation, not whole-pipeline memory. No disk caching, plotting, or algorithm
optimization is introduced.
