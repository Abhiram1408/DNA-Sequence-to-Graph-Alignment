# Profile-driven synthetic DAGs, version 1

These are controlled algorithmic workloads inspired by GGBS measurements, not
biologically fitted genomes. The existing `generate` command is unchanged.

```sh
python -m dag_align generate-profile --family mhc_57 --segments 500 \
  --num-reads 100 --seed 504 --output data/my_mhc_validation
```

The output directory must be new and outside directories named `raw`. No existing
files are overwritten. Use `--total-bases` to override the family budget. Counts
of 1,000, 10,000, or 50,000 segments use the same implementation; those sizes have
not been generated or performance-tested in this initial release.

A JSON file passed with `--config` accepts `ProfileConfig` fields. Explicit CLI
options override corresponding JSON fields. Besides size/seed settings, controls
include `branch_probability`, `alternatives` (2–8), `components`, `gc`,
`short_fraction`, `length_sigma` (0–3), `repeat_fraction`, `repeat_copies`,
`tandem_fraction`, `branch_spacing_bases` (at least 15), `read_length`,
`error_fraction`, `error_rate`, `substitution_fraction`, and `insertion_fraction`.
Deletion probability is the remainder of the edit mixture.

| Family | Default bases/segment | Components | Bubble probability per construction step | Alternatives | GC target |
|---|---:|---:|---:|---:|---:|
| Ebola | 32 | 1 | 0.08 | 2 | 41.207% |
| C490 | 40 | 1 | 0.18 | 2 | 53.712% |
| Ecoli_K12 | 48 | 8 | 0.12 | 3 | 50.170% |
| MHC-57 | 32 | 1 | 0.55 | 3 | 44.646% |
| SARS-CoV-2 | 6 | 1 | 0.80 | 4 | 39.829% |
| Yeast | 20 | 1 | 0.50 | 2 | 38.558% |

Bubble probability is not the final fraction of branching vertices: a bubble
consumes multiple segments. Each component is a chain of ordinary segments and
serial reconvergent bubbles. There are no nested bubbles or inter-bubble
cross-links. Each bubble's reconvergence connector contains at least 15 bases,
limiting successive branch decisions inside a 15-base walk. This does not bound
all longer graph walks or guarantee cheap indexing for every possible k.

Lengths use mandatory positive lengths/connector spacers plus normalized
lognormal weights; a configured subset of non-spacer segments stays at one base.
Largest-remainder allocation satisfies the exact total nucleotide budget.
Infeasible spacing budgets or absence of a sufficiently long path raise explicit
errors; budgets are never silently increased. Only components with eligible
start positions contribute reads; extremely short components may be unsampled.

Sequence blocks are GC-controlled A/C/G/T draws. Optional blocks (up to 32 bases)
are reused with a template-use cap, and tandem motifs have lengths 1,2,3,4,6.
C490 templates have at most two deliberate uses; MHC allows twenty and more
low-complexity blocks. This cap does not prohibit coincidental sequence matches.
Block copying is an approximation of duplication, not a fitted repeat model.

## Reads and truth

`num_reads` is the total across both categories, not the count per category.
Defaults produce 50 exact reads and 50 error-category reads per 100-read dataset.
Sampling chooses uniformly among eligible nucleotide start positions, then
randomly among successors capable of completing the requested source length.
It is not uniform over haplotypes or graph paths. Source walks are 100 bases by
default. Error reads have Bernoulli edit events per source base (default 2%), with
50% substitutions, 25% insertions, and 25% deletions. An insertion emits an extra
base followed by the current source base. Therefore error-query lengths vary and
some error-category reads have zero edits. The measured rate is edits/source
bases; it is not an optimal alignment score.

Each directory contains:

- `graph.gfa`: multi-base segments, unique IDs, forward `0M` links, DAG.
- `short_match.fasta`, `short_err.fasta`: ordinary project-readable FASTA.
- `truth.json`: explicit `profile_synthetic_truth_v1` schema. Each record stores
  its category, query, source sequence, original segment/offset/orientation
  coordinates for every source base, M/X/I/D operations, explicit X/I nucleotide
  payloads, edit count, and realized source-normalized edit rate.
- `manifest.json`: resolved config, artifact SHA-256 checksums, generation
  metadata, profile deviations, and independently computed validation statistics.

Coordinates are zero-based. Truth describes the generating path and transcript,
not a unique or globally optimal alignment. The truth schema is intentionally
separate from GGBS/VG annotation JSON and the legacy generator's vertex-path
`truth.json`; those consumers must not treat these formats as interchangeable.
GFA and FASTA work with existing parsers; no annotation-loader changes were made.

Validate saved files without invoking generation or alignment:

```python
from dag_align.preprocessing.profile_validation import validate_profile_dataset
statistics = validate_profile_dataset("data/my_mhc_validation")
```

The validator checks Kahn DAG acyclicity, link/sequence compatibility, weak
components, degree limits, exact budgets, ID consistency, every recorded path
transition and coordinate, source spelling, complete edit consumption, read
reconstruction from explicit edits, exact-category correctness, and checksums.

## Deliberate deviations and limitations

All families omit reverse links, overlaps, cycles, and ambiguous bases. Ebola's
cyclic reference is represented by forward variation modules; C490 retains only
an abstract normalized topology. Ecoli's 127-base overlaps and cyclic components
are not reproduced; eight separate components are a scalable approximation, not
its measured component histogram. MHC's nested/higher-degree structures and
SARS-CoV-2's hubs (up to degree 222) are simplified. SARS has a 6-base mean rather
than the measured 1.32 because connector spacers protect the k-mer workload.
Yeast's one-base segments and long tail are approximated, not percentile-fitted.

Size rescaling substantially increases boundary-crossing reads in families whose
real graphs contain long segments. GC targets assume symmetric A/T and C/G;
individual nucleotide asymmetry, empirical 15-mer spectra, homopolymer tails,
biological correlations, and real haplotype frequencies are not fitted.

Generation uses O(V+E+B) graph/sequence storage plus O(read_count * source_length)
truth storage; length allocation sorts V fractional remainders. JSON truth is
materialized in memory and may be large in future runs. Determinism is intended
for the same configuration and Python implementation/version. No persistent
indexing, candidate discovery, alignment, or benchmark orchestration is added.

Initial artifacts live under `data/synthetic_profiles_v1/`, with seeds 501–506
in family order and 500 segments / 100 reads each. `summary.json` collects all
six observed statistic records. No larger datasets were generated.
