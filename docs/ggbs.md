# GGBS collection and local-region alignment

The raw files in this workspace are under `data/raw/`, not `data/ggbs/raw/`.
Discovery searches beneath a supplied root and records the actual locations;
it does not move or rename source files. Generated manifests and processed
artifacts are under `data/ggbs/`. All commands below run from `Project/`.

## Inventory and compatibility

```bash
.venv/bin/python -m dag_align ggbs-inventory --root data \
  --output data/ggbs/manifests/collection.json
```

The executed inventory found six graphs, twelve FASTA read sets, and twelve
JSON annotation files. Every read set contains 10,000 reads of length 100.
All **120,000 ordinal read/annotation sequence associations** passed validation.
There were no unmatched files. Each raw file has a recorded SHA-256 fingerprint.

| Stable dataset ID | Graph file | Read/annotation stem | Segments / links | Alignment backend compatibility |
|---|---|---|---:|---|
| `ebola` | `ebola.gfa` | `a_ebola_0M_reads` | 7 / 8 | Supported via bounded cycle unrolling; annotation boundary discrepancies |
| `c490` | `C490.gfa` | `e_C490_reads` | 16 / 22 | Reverse orientations require a new backend |
| `ecoli_k12` | `Ecoli_K12.gfa` | `c_Ecoli_K12_blunt_reads` | 621 / 325 | Reverse orientations and `127M` overlaps unsupported |
| `mhc_57` | `MHC-57.gfa` | `f_MHC-57_reads` | 980 / 1,399 | Supported; oracle-region validation passed |
| `sars_cov2` | `SARS-CoV2.gfa` | `b_cov_reads` | 39,253 / 95,440 | Reference contains `N`; ambiguity semantics not implemented |
| `yeast` | `yeast.gfa` | `d_lievito_reads` | 49,410 / 67,320 | Supported; oracle-region validation passed |

Each stem has a `short_match` group and a `short_err` group with `_err` appended
to the filename stem. Filename aliases establish collection relationships, not
coordinate truth. The inventory reports missing annotations and unmatched files.
Raw inspection retains GFA records, orientations, overlaps, and tags. `P` records
are retained as metadata; they do not add edges. Cycle diagnostics use declared
segment directions and are not an oriented-walk interpretation for reverse links.

## Shared modules

- `preprocessing/collection.py`: discovery, stable IDs, relationships, fingerprints,
  collection inspection, and output protection.
- `preprocessing/reference.py`: raw GFA, supported-reference traversal, original
  positions, cycle diagnostics, bounded DAG extraction, and coordinate export.
- `preprocessing/annotations.py`: JSON arrays/JSONL, sequence-verified association,
  node-map inference, edit reconstruction, and independent path auditing.
- `indexing/reference.py`: graph-walk k-mers on cyclic references and seed-based
  candidate positions. It does not import or access annotations.
- `algorithms/dp.py`: the existing recurrence and traceback with a configurable
  alignment mode; global is still the default.
- `evaluation/ggbs.py`: distinct oracle and blind workloads, timings, coordinate
  recovery, annotation incompatibility reporting, and reproducible artifacts.

This preserves the five logical tiers and uses the existing Python package and
exact DP engine. Dataset names appear in collection metadata, never in alignment
logic. Raw node identifiers are not assumed to equal annotation node IDs.
Inference supports a unique constant numeric shift and a shared segment prefix,
constrained by sequence evidence. Supply `--node-map mapping.json` for other
correspondences. The JSON object maps annotation node strings to GFA segment strings.
Ambiguous inference fails explicitly; subsequent audits check every record.

Associations retain ordinal IDs (`record_000001`), FASTA names, and annotation
names separately. Every sequence is checked. Duplicate sequences are counted
and never collapsed into a sequence-keyed dictionary. Reordering that changes
ordinal sequence pairs fails instead of guessing identities.

## Alignment and extraction semantics

`align_dp(graph, read, mode="query_global_graph_local")` consumes the entire query
but may start and finish anywhere in the selected DAG. A virtual-source edge to
every vertex permits arbitrary starts and leading insertions. All vertices are
possible endpoints. The empty reference subpath is allowed, costing the query
length; an empty query therefore scores zero. No query bases are freely clipped.

Extraction walks upstream by the configured flank, then unfolds all forward
walks for `read_length + 2*flank + extra_bases` nucleotide layers. Vertices at the
same original position and layer may merge. Every edge advances one layer and
projects to an actual reference transition. Cycles therefore produce additional
copies, not deleted edges or invented shortcuts. A vertex-budget overflow fails
explicitly. Paths beyond the depth bound are excluded and frontier transitions
are counted in metadata.

Each exported vertex records original segment, zero-based offset, orientation,
and `copy` (its nucleotide layer). All positions are checked against raw labels
and links. Each region directory contains `graph.gfa` and `coordinates.json`.
The latter includes dataset ID, source graph hash, read association, workload,
candidate number, and extraction parameters. Reports preserve the source hashes
and fail if those source files change during the run.

Exactness is **within each selected DAG**. Blind seed selection is heuristic and
does not guarantee that the genome-wide optimum is included. Candidate counts,
ignored hits, and index truncation are reported. One traceback is recovered per
region; multiple observed optimal coordinate paths are reported, but a single
observed path does not establish uniqueness.

## Reproduce the Ebola validation

```bash
.venv/bin/python -m dag_align ggbs-validate --root data --dataset ebola \
  --workload oracle --read-ids 1,2,34,95,98,114,168 \
  --output data/ggbs/processed/ebola/oracle_short_match

.venv/bin/python -m dag_align ggbs-validate --root data --dataset ebola \
  --workload blind --read-ids 1,2,3,4,5,6,7,8,9,10,34,95,98,114,168 \
  --output data/ggbs/processed/ebola/blind_short_match

.venv/bin/python -m dag_align ggbs-validate --root data --dataset ebola \
  --condition short_err --workload blind --limit 10 \
  --output data/ggbs/processed/ebola/blind_short_err
```

Observed results:

- All 10,000 exact-match read sequences associate with their JSON records.
  Inferred node mapping is `annotation node = GFA segment + 100`.
- All annotated sequences reconstruct, but only 9,850 coordinate paths obey the
  supplied `0M` GFA links. There are 215 reads with multiple mappings.
- Oracle selection: reads 1, 2, and 98 score zero and recover their full coordinate
  paths; reads 34, 95, 114, and 168 are reported as `annotation_incompatible`.
- Blind selection: all 15 reads return graph-valid alignments. The 11 with valid
  annotations score zero and recover the full coordinate paths. The four
  inconsistent cases score 2, 5, 3, and 8 respectively; coordinate accuracy is
  recorded as unknown, not incorrect, against those incompatible annotations.
- Blind `short_err`: all first 10 reads recover the annotated coordinate path;
  scores are `2, 2, 3, 2, 3, 2, 1, 3, 2, 2`. Across the full annotation audit,
  9,851 paths are valid and 149 have incompatibilities.

Example recovered zero-based, half-open intervals:

| Read | Original positions | Edit distance |
|---|---|---:|
| 1 | segment `5[424:524]` | 0 |
| 2 | segment `7[3334:3434]` | 0 |
| 98 | segment `4[7:19]` followed by `6[0:88]` | 0 |

The 150 incompatible exact-match annotations exit segment 1 at 3,023 rather than
3,031 (49 reads), segment 3 at 1,345 rather than 1,348 (53), or segment 5 at 3,879
rather than 3,884 (48). The omitted suffixes match the next segment's prefix,
suggesting an overlap/conversion discrepancy, but the source links declare `0M`.
No normalization is applied. Source provenance must resolve that discrepancy
before those coordinates can serve as graph-valid ground truth.

## Progressive integration and measurements

After the Ebola correctness checks passed, these generic commands each recovered
all ten selected reads at edit distance zero with exact coordinate paths:

```bash
.venv/bin/python -m dag_align ggbs-validate --root data --dataset mhc_57 \
  --limit 10 --output data/ggbs/processed/mhc_57/oracle_short_match
.venv/bin/python -m dag_align ggbs-validate --root data --dataset yeast \
  --limit 10 --output data/ggbs/processed/yeast/oracle_short_match
```

All 10,000 exact-match annotations in each of these two datasets pass path and
sequence auditing. This is oracle-region validation; blind mapping on these
larger references is not yet validated. C490, E. coli, and SARS-CoV-2 are
inventoried with their capabilities reported, but not transformed or aligned.

`report.json` separates index construction, candidate selection, region
extraction, and DP time. Alignment timing includes `tracemalloc` overhead;
memory is traced Python allocation peak, not process RSS. Annotation auditing
and artifact writing are excluded. Coordinate-path recovery includes deleted
reference bases and is stricter than start recovery.

The collection workflow accepts `--algorithm exact` (default) or
`--algorithm banded`, with `--band-width` defaulting to 16 for banded runs.
Both use the same extraction, coordinates, and annotation audit. A width at
least the query length includes every DP state; narrower bands remain heuristic.

```bash
.venv/bin/python -m dag_align ggbs-validate --root data --dataset ebola \
  --read-ids 1,2,98,34 --algorithm banded --band-width 100 \
  --output data/ggbs/processed/ebola/banded_validation/full
```

Omit the algorithm options for the exact run, or set `--band-width 0` for the
narrow run, using separate output directories. The executed four-read validation
produced byte-identical region graphs and coordinate maps for all three runs:

| Read | Exact score | Width 100 | Width 0 |
|---|---:|---:|---:|
| 1 | 0 | 0 | 100 |
| 2 | 0 | 0 | 98 |
| 98 | 0 | 0 | 96 |
| 34 | Annotation incompatible | Annotation incompatible | Annotation incompatible |

Both exact and full-band runs recovered all three valid coordinate paths.
Narrow-band results remained graph-valid but disagreed with all three exact
scores and recovered none of the full coordinate paths. No alignment failures
or empty-reference results occurred in this Ebola selection; integration tests
also exercise those reporting cases.

Banded validation evaluates exact DP on **every identical candidate DAG** outside
the measured banded alignment. `candidate_alignments` reports each candidate's
score, exact score, difference, status, and aligner metadata. Per-read
`exact_score` is the minimum exact score across that same candidate set;
`selected_region_exact_score` refers specifically to the candidate chosen by
the selected algorithm. `optimal_score_agreement` is null for skipped reads,
false for failures or score differences, and true for an equal valid score.
`exact_verification_s` accounts separately for the reference computation.

Restricted results retain `optimality_scope="selected_states"` and do not claim
an algorithmic optimality guarantee, even if verification observes agreement.
Empty-reference alignments retain the aligner's valid all-insertion semantics
but set `graph_position_recovered=false`; they are counted separately from
alignment failures. No exact-DP fallback replaces failed or suboptimal banded
results. Guarantees refer to selected regions, never the whole reference graph.

The original four-algorithm global benchmark is unchanged. Combined optimization,
scalable indexing, complete ambiguity analysis, and large-scale benchmarking
remain future work. Do not compare oracle and blind timing as though they were
equivalent workloads.

## Regression checks

```bash
.venv/bin/python -m pytest -q
```

55 tests pass, including the original 19. Added coverage includes independent
exhaustive subpath/Levenshtein checks on 100 random DAGs; query insertions,
deletions, substitutions, empty queries and ties; cycle unrolling; original
coordinates; annotation edits and invalid boundaries; repeated-sequence
association; node mapping; collection discovery; protected raw output paths;
cross-link seeds; generic oracle/blind workflows; and real Ebola multi-segment
regression. The external Ebola test skips when raw data are absent.
Additional banded tests cover full-band equivalence, narrow-band limitations,
CLI algorithm selection, identical-region validation, failure/empty-reference
reporting, and a small real Ebola integration run (skipped if raw data are absent).
