# Project architecture — the agreed five logical tiers

**Objective:** Align a complete query sequence to a source-to-sink path in a DNA variation DAG, using four comparable methods. These are **logical modules in a local Python process**, not five servers, APIs, or database tiers.

```text
             +-----------------------------+
Tier 1       | CLI / experiment configuration|
             +---------------+-------------+
                             |
             +---------------v-------------+
Tier 2       | Experiment orchestration      |
             | algorithm controller, metrics  |
             +---------------+-------------+
                             |
             +---------------v-------------+
Tier 3       | Alignment algorithm layer      |
             | exact DAG DP     | k-mer + DP  |
             | graph banded DP  | combined    |
             +---------------+-------------+
                             |
             +---------------v-------------+
Tier 4       | Genomic processing + indexing  |
             | FASTA/FASTQ parser, GFA parser |
             | nucleotide DAG, topo sort,     |
             | bounded graph-walk k-mer index |
             | synthetic variation generator |
             +---------------+-------------+
                             |
             +---------------v-------------+
Tier 5       | File-based dataset/results     |
             | FASTA/FASTQ, GFA, truth JSON,  |
             | metrics CSV/JSON, figures      |
             +-----------------------------+
```

## Execution

1. User selects algorithm and configuration in the CLI.
2. Parser imports DNA reads and supported GFA1 graph subset; topo validation rejects cycles.
3. The graph expands multi-base segments into individual nucleotide vertices.
4. The algorithm controller selects one of four independent strategies.
5. K-mer variants build/reuse an index of actual graph-walk seeds. Candidate path unions are full source-to-sink paths, ensuring the same *global* alignment objective as exact DP.
6. Banded variants compute graph-depth-aligned bands and restrict active query/vertex DP states.
7. Each algorithm returns the score, traceback path, edit-operation transcript, and state/transition counts.
8. The benchmark independently calculates exact scores, verifies graph-valid transcript for every successful result, measures each algorithm and records disagreements.
9. Files are saved as JSON, CSV and (optionally) Matplotlib PNG plots.

## Future extension (excluded from initial implementation)

An *Agentic AI Experiment Optimizer* could access the existing controller/benchmark API through controlled tool calls. It would inspect graph/read statistics, propose `k`, band widths and algorithm choices, execute *batch-level* experiments, and validate correctness against exact results. Its LLM inference, tool calls, tuning time and failures must be included in any cost comparison. No AI framework is part of the baseline deliverable.
