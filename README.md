# CS501 — DNA Sequence-to-DAG Alignment Research Project

**Project Team 4** · Advanced Algorithms

A runnable, pure-Python research implementation of the four proposed algorithms for **global unit-cost edit-distance alignment of a read against a source-to-sink path through a nucleotide-labelled DAG**:

1. **Exact DAG-DP baseline** with complete path and edit-operation traceback.
2. **K-mer index + candidate-region DP**, using bounded graph-walk seeds, shortest source/sink extensions, and exact DP inside selected candidate path unions.
3. **Graph-aware banded DP**, using approximate DAG depth coordinates to restrict query/vertex states.
4. **Combined K-mer + banded DP**, applying both forms of search-space restriction.

The latter three methods are *heuristics*: valid scores are not necessarily globally optimal. The benchmark reports optimal-score agreement against the exact baseline; it never treats a valid traceback alone as proof of optimality.

The project also supports **query-global, graph-local exact and banded DP** on
bounded DAGs extracted from supported references, including cyclic references.
Recent additions include six GGBS-inspired synthetic graph families, reusable
batch-filtered reference indexes, a four-configuration local-region benchmark,
and completed experiments at 5,000, 10,000, and 50,000 segments per family.
The original `align` and `benchmark` commands retain global alignment semantics.

## Choose a workflow

| Task | Commands | Details |
| --- | --- | --- |
| Small synthetic global-alignment experiments | `generate`, `align`, `benchmark` | Examples below |
| Generate controlled GGBS-inspired DAGs and read truth | `generate-profile` | [Profile generation](docs/profile_synthetic.md) |
| Compare exact/banded alignment on fixed local regions | `benchmark-profile` | [Benchmark methodology](docs/profile_benchmark.md) |
| Inspect real GGBS files and validate oracle/blind alignments | `ggbs-inventory`, `ggbs-validate` | [GGBS workflow](docs/ggbs.md) |
| Review completed multi-scale experiments | Saved CSVs, figures, and analysis | [Comparative analysis](results/benchmarks_v1/analysis/comparative_analysis.md) |

## Install

Python 3.10+ is required. From this project directory:

```bash
python -m pip install -e ".[dev,plots]"
pytest -q
```

If you cannot install the package, run commands from the repository with `PYTHONPATH=src python -m dag_align ...` (on Windows, set `PYTHONPATH=src` through PowerShell or cmd first).

No cloud credentials, external bioinformatics packages, databases, web services, or GPUs are required. Matplotlib is an *optional* visualization dependency.

## Generate a reference DAG and synthetic sequencing reads

```bash
dag-align generate --config configs/synthetic_small.json --output data/synthetic_small
```

This creates:

- `graph.gfa`: forward-direction, zero-overlap single-nucleotide segments representing variation bubbles.
- `reads.fasta`: reads generated from valid reference paths, with configurable substitutions, insertions, and deletions.
- `truth.json`: the *generating* vertex path for each read (not always the unique edit-distance optimum).
- `generator_config.json`: the exact reproducible settings and random seed.

You can also override core settings:

```bash
dag-align generate --output data/custom --reference-length 120 \
    --variation-sites 15 --num-reads 25 --error-rate 0.04 --seed 7
```

## Run an individual algorithm

```bash
dag-align align --graph data/synthetic_small/graph.gfa \
    --reads data/synthetic_small/reads.fasta --algorithm baseline \
    --output results/baseline.json

dag-align align --graph data/synthetic_small/graph.gfa \
    --reads data/synthetic_small/reads.fasta --algorithm kmer --k 6 \
    --output results/kmer.json

dag-align align --graph data/synthetic_small/graph.gfa \
    --reads data/synthetic_small/reads.fasta --algorithm banded \
    --band-width 12 --output results/banded.json

dag-align align --graph data/synthetic_small/graph.gfa \
    --reads data/synthetic_small/reads.fasta --algorithm combined \
    --k 6 --band-width 12 --output results/combined.json
```

Use `--fallback-full` only with the `kmer` or `combined` algorithm if a no-candidate or incomplete restricted alignment should be retried using exact DP. Report fallback-enabled timings separately; never claim them as pure optimized runs.

## Compare all four algorithms

```bash
dag-align benchmark --graph data/synthetic_small/graph.gfa \
    --reads data/synthetic_small/reads.fasta \
    --truth data/synthetic_small/truth.json \
    --k 6 --band-width 12 --repeats 3 \
    --output results/experiment_01
```

Outputs:

| File | Contents |
| --- | --- |
| `raw_results.csv` | Every run, read, score, exact-score agreement, runtime, Python-traced memory, DP states, and candidate size |
| `summary.csv` | Per-algorithm mean/median/stdev runtime, memory, state counts, optimal-score agreement, path recovery |
| `summary.json` | Configuration, graph summary, index build time, index truncation, experiment notes, summary data |
| `runtime.png`, `memory.png`, `states.png`, `correctness.png` | Optional plots if Matplotlib is installed |

**Important metric definitions:**

- `optimal_score_agreement`: whether the candidate score matches exact **global** DAG-DP, even if multiple optimal paths exist.
- `path_recovered`: whether the chosen graph vertex path exactly equals the synthetic generating path; this is stricter and not equivalent to score agreement.
- `dp_states`: attempted alignment cells (may include cells unreachable due to restricted predecessors).
- `peak_python_kib`: peak traced Python allocations during the alignment call. It is **not** overall process RSS.
- Index build time and traced Python allocation peak are recorded separately and excluded from per-read calls. Benchmark timings include the same memory-tracing overhead for each algorithm.
- Exact baseline scores are computed separately for reference, and this verification cost is excluded from timed optimized runs.
- Benchmark outputs are empirical measurements made on your machine, not claimed performance improvements or extrapolated numbers.

Use `ggbs-validate` for GGBS local-read experiments. Passing compatible GGBS files
to `benchmark` still requests global source-to-sink alignment, which is a different
objective. Its optional `--truth` accepts the legacy generator's vertex-path
schema, not profile truth or GGBS annotation JSON.

## Generate profile-based datasets

Supported family IDs are `ebola`, `c490`, `ecoli_k12`, `mhc_57`, `sars_cov2`, and
`yeast`. These are controlled algorithmic workloads inspired by GGBS statistics,
not reconstructions of the biological references. They use forward, zero-overlap
DAGs with configurable segment lengths, branching, components, GC content,
repeats, and sequencing errors.

```bash
dag-align generate-profile --family mhc_57 --segments 500 \
    --num-reads 100 --seed 504 --output data/my_mhc_profile

dag-align benchmark-profile --dataset data/my_mhc_profile \
    --reads-per-category 50 --repeats 3 --k 15 --width 32 \
    --output results/my_mhc_profile
```

Generation requires a new output directory outside directories named `raw`.
Benchmark output must also be new and outside its input dataset directory.
Use distinct output paths when rerunning these examples.

Each dataset contains `graph.gfa`, `short_match.fasta`, `short_err.fasta`,
`truth.json`, and `manifest.json`. By default, the requested read count is split
equally between exact and error categories; source walks are 100 bases and the
error category uses a 2% edit-event rate. Some error-category reads can have zero
edits. Truth records original segment/offset coordinates and explicit edit
transcripts; the manifest records configuration, checksums, and independent
validation statistics. Profile truth uses its own schema and describes the
generating path, not necessarily a unique optimal alignment.

See [profile generation](docs/profile_synthetic.md) for configuration fields and
validation APIs. Its initial-release size notes describe the original 500-segment
artifacts; the larger completed experiments are listed below.

## Benchmark local-region configurations

`benchmark-profile` validates the saved dataset, selects the first N reads from
each category, and runs four configurations:

| Configuration | Region selection | Alignment |
| --- | --- | --- |
| `exact` | Known-source region from truth | Exact DP |
| `banded` | Same known-source region | Banded DP |
| `kmer_exact` | Blind k-mer candidate discovery from query sequences | Exact DP on every candidate |
| `kmer_banded` | Same blind candidate regions | Banded DP on every candidate |

All four consume the whole query but permit arbitrary start/end positions within
the selected DAG. Exactness is limited to those regions. Direct and blind runs
have different search workloads; compare exact versus banded within each pair.
Blind discovery never receives truth coordinates.

One batch-filtered index and each read's prepared regions are reused across
configurations and repetitions. Defaults are k=15, width=32, four candidates,
20,000 seed hits, 250,000 index occurrences, and 50,000 vertices per region.
Unlike `align`/`benchmark`, this command names the band option `--width`.

| Output | Contents |
| --- | --- |
| `per_read.csv` | Every selected read/repetition, including failures and skips |
| `candidate_alignments.csv` | Candidate scores, DP states, region fingerprints, and same-region exact comparisons |
| `runs.csv`, `summary.csv` | Per-repetition and per-configuration metrics |
| `memory.csv` | Separate traced-memory alignment replays; `--no-memory` records explicit unmeasured entries |
| `benchmark_config.json` | Parameters, input checksums, selected IDs, regions, diagnostics, and shared preparation costs |

Timing runs use `perf_counter` without memory tracing. Memory is measured in a
separate replay and excludes already resident reference, index, and region
storage. Index construction is reported separately from per-read processing.
Shared preparation is executed once; attributed per-configuration pipeline costs
must not be summed across algorithms. See [benchmark methodology](docs/profile_benchmark.md)
for precise timing, throughput, memory, and score-agreement definitions.

## GGBS inventory and validation

With the external collection present under `data/raw/`:

```bash
dag-align ggbs-inventory --root data --output data/ggbs/manifests/collection.json

dag-align ggbs-validate --root data --dataset ebola --workload oracle \
    --limit 10 --output results/ebola_oracle_example

dag-align ggbs-validate --root data --dataset ebola --condition short_err \
    --workload blind --algorithm banded --band-width 32 \
    --index-mode batch_filtered --limit 10 --output results/ebola_blind_example
```

Inventory discovers graphs, reads, and annotations and verifies sequence
associations. Oracle experiments use audited annotation coordinates; blind
candidate discovery uses only reads and the reference. Banded validation checks
exact scores on the same candidate DAGs outside the measured banded alignment.
Unsupported references and incompatible annotations are reported explicitly.

Blind indexing supports `full` and `batch_filtered` modes. Batch filtering stores
only seeds needed by the selected queries but still scans the reference.
The Python API in `evaluation/prepared_index.py` supports process-local reuse
with reference/configuration/integrity and query-seed coverage checks; there is
no persistent disk cache. Optional `--profile-index-memory` measures index
allocations through a separate construction. See [GGBS documentation](docs/ggbs.md)
for coordinate export, bounded cycle unrolling, and annotation compatibility.

## Completed experiments and findings

Saved results cover **six synthetic families × three scales (5K, 10K, 50K
segments)**, with 100 reads per dataset (50 per category), three timing repetitions,
and one memory replay per read/configuration. All 21,600 timing observations and
7,200 memory replays completed without failed or skipped reads.

- Width-32 banding reduced evaluated DP states by 45.6–47.8% and provided
  1.74–1.92× alignment speedups against exact DP on the same regions.
- Per-read best-score agreement was 100% within both exact/banded pairs, but
  350 of 5,041 blind candidate regions had worse banded scores. Agreement on the
  best candidate does not guarantee every candidate's optimum is retained.
- Blind discovery missed the known-source exact score for 10 of 1,800 reads.
  This search limitation is separate from same-region banding agreement.
- Increasing reference size 10× changed local alignment time by only
  0.89–1.19×, while index construction grew about 10×. Local region sizes remained
  similar; these measurements do not establish whole-reference alignment scaling.

These are measurements of the saved workloads and implementation, not general
performance guarantees. The [comparative analysis](results/benchmarks_v1/analysis/comparative_analysis.md)
contains methodology, limitations, tables, and 13 figures.

| Location | Artifacts |
| --- | --- |
| `data/synthetic_profiles_v1/` | Initial six 500-segment validation datasets |
| `data/synthetic_bench_v1/` | Profile datasets used for larger experiments |
| `results/benchmarks_v1/scale_5000/`, `scale_10000/`, `scale_50000/` | Per-family benchmark outputs and per-scale comparisons |
| `results/benchmarks_v1/scaling_5000_10000_50000.csv` | Cross-scale comparison |
| `results/benchmarks_v1/analysis/` | Analysis script, report, CSV tables, PNG/SVG figures |

To regenerate analysis tables and figures from saved results, install the separate
dependencies in `results/benchmarks_v1/analysis/requirements.txt` and run
`python results/benchmarks_v1/analysis/analyze.py` from the project root. This
recomputes analysis artifacts without rerunning benchmarks. The report includes
instructions for a separate analysis environment.

## Architecture (five logical tiers)

| Tier | Implementation |
| --- | --- |
| Presentation | `cli.py`: run selection, configurations, JSON output |
| Experiment orchestration | `orchestration.py`, `evaluation/benchmark.py`, `ggbs.py`, `profile_benchmark.py`, `prepared_index.py`: global/local workloads, metrics, and shared preparation |
| Algorithm/computation | `algorithms/dp.py`, `banded.py`, `optimized.py`: four configurations |
| Data processing/indexing | `graph.py`, `preprocessing/*`, `indexing/*`: DAG construction, seed paths, synthetic generation |
| Storage | Local FASTA/GFA/JSON/CSV + optional PNG outputs; no database |

The *future agentic AI optimization layer* is intentionally **not implemented**. A future planner could call the same experiment/benchmark interfaces at batch level. It should be evaluated against simpler parameter tuning and must count LLM and tuning overhead.

## Exact alignment semantics

The default `global` mode aligns the *entire query* to the *entire spelled sequence of one source-to-sink graph path*. Unit-cost insertion, deletion, and substitution; a match costs zero. The exact DP API also accepts `mode="query_global_graph_local"`, allowing arbitrary graph-subpath endpoints while consuming the complete query. The GGBS commands use this mode.

For each DAG vertex `v` with nucleotide label `b(v)`, predecessors `pred(v)`, and query prefix of length `i`, the minimum cost satisfies:

```
D(i,v) = min(
    D(i-1,v) + 1,                           # insert query base
    min_{u in pred(v)} D(i,u) + 1,           # delete reference base
    min_{u in pred(v)} D(i-1,u) + [S[i-1]!=b(v)]
)
```

A virtual source with `D(i,SRC)=i` supports leading insertions; graph vertex processing in topological order supports reference deletions. The final score is the minimum `D(m,sink)` over **original** sinks. Full traceback is stored.

For `m` query characters and nucleotide-level DAG with `V` nodes and `E` edges, exact alignment runs in **O(m(V+E))** time and uses **O(mV + V+E)** space with traceback.

The banded method computes a depth-aware estimated read coordinate for each graph vertex and restricts DP to a ±`band_width` interval. Such bands are *heuristic*, especially on variation graphs with paths of different lengths, and may exclude optimal alignments. A seed-selected candidate graph is the union of **complete valid source-to-sink paths** passing through chosen graph-walk seeds; this prevents accidental conversion from global to local alignment but may exclude the best path.

## Input format constraints

- Reads: multiline FASTA, or standard **four-line** FASTQ, optionally gzip compressed; accepts A/C/G/T only. No `N` ambiguity support in v1.
- GFA: `H`, `S`, and `L` records from a documented GFA1 subset. Every `L` must be **`+`/`+` with explicit `0M` overlap**. Multibase `S` segments are expanded to individual nucleotide nodes; one-character segments preserve IDs. Reverse-complement orientations, nonzero/unknown overlaps, tags requiring semantic interpretation, GFA paths/walks, and graph cycles are **rejected**, not silently transformed.
- The original `align`/`benchmark` GFA parser still requires a DAG. The separate GGBS preprocessing path retains raw cycles and constructs bounded DAGs by nucleotide-depth unrolling, recording original coordinates and excluded frontier transitions. Its executable backend currently requires A/C/G/T and forward `+/+ 0M` links; other features are inventoried and rejected explicitly for alignment.
- K-mer indexing enumerates **actual directed graph walks**, including node boundaries, up to `--max-index-occurrences` (default 250,000). A truncated index is identified in outputs. In highly branching graphs, possible k-mer walks can grow exponentially in `k`.
- Seed-guided candidate construction uses shortest path extensions before and after selected seeds. It is a simple reproducible baseline for candidate selection, **not** a biologically sophisticated long-read seeding/chaining model.

## Datasets and research scope

1. **Synthetic variation DAGs:** primary correctness validation with known generating paths, controllable errors, variations, and seeds.
2. **Genome Graphs Benchmark Suite (GGBS):** external GFA, reads, and JSON annotations. The generic workflow discovers all supplied datasets; supported references can be cyclic before bounded extraction. See the collection compatibility and validation results in [docs/ggbs.md](docs/ggbs.md). Not downloaded automatically.
3. **Chatterjee Lab BEEP:** supplementary CRISPR base-editing case study. The `.ab1` Sanger chromatograms are **not** directly readable by this CLI; extracting usable target/read sequences and constructing variation graphs is separate manual preprocessing. The project does not falsely treat mixed Sanger signals as individually phased ground-truth reads.

## Tests

```bash
pytest -q
```

Includes exact matches, substitutions, insertions, deletions, empty query, path selection, cyclic rejection, GFA parsing, cross-node k-mer seeds, synthetic reproducibility, benchmark outputs, and **100 independent random small DAG comparisons against exhaustive path enumeration and ordinary Levenshtein distance**.

Additional coverage checks query-global/graph-local alignment against exhaustive
subpaths, full/narrow bands, cycle unrolling and coordinates, annotation auditing,
batch-filtered indexes, prepared-index reuse and invalidation, separate index
memory measurement, profile generation/validation, and fixed-profile benchmark
accounting. External-data integration tests skip when their required files are
absent.

## Limitations and next experiments

- This is a self-contained **research prototype**. It does not compete with production GraphAligner/PaSGAL; performance and correctness must be empirically measured on the target hardware.
- The k-mer candidate method intentionally has false negatives; a read with no seeds returns `no_candidates` unless fallback is selected.
- The simple graph-depth band can return `no_alignment` or a valid but **suboptimal** alignment at narrow widths.
- Python overhead, graph path materialization, and traced memory influence measured performance. Ensure benchmark conditions are consistent and scale datasets carefully.
- Variation graph branching may dominate k-mer storage; use bounded index settings and report truncation.
- Local-region benchmarks hold prepared regions and truth in memory; alignment-only memory peaks do not represent total pipeline memory. Blind selection can miss the best locus even when all returned alignments are valid.
- Future work: seed chaining, anchor-informed graph bands, richer GFA support, parallelism, quality-aware scoring, deterministic parameter search, then agentic experimentation.
