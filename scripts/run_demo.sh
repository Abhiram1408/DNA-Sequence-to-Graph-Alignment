#!/usr/bin/env bash
set -euo pipefail

# Run from the project root after `python -m pip install -e ".[dev,plots]"`.
dag-align generate --config configs/synthetic_small.json --output data/synthetic_small
dag-align benchmark \
  --graph data/synthetic_small/graph.gfa \
  --reads data/synthetic_small/reads.fasta \
  --truth data/synthetic_small/truth.json \
  --k 6 --band-width 12 --repeats 3 \
  --output results/demo
pytest -q
