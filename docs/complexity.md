# Complexity analysis and experimental interpretation

Let `m` = query length; `V/E` = nucleotide-level DAG nodes/edges; `K` = k-mer walk occurrences indexed; `H` = seed hits examined; `P/Ep` = candidate graph nodes/edges; `A` = active DP cells; `T` = visited incoming transitions for those cells; `B` = band-planning cost; `R` = candidate grouping and region construction cost.

| Method | Time per read (excluding index build) | DP + graph and index space (traceback retained) |
|---|---|---|
| Exact DAG-DP | O(m(V+E)) | O(mV+V+E) |
| K-mer + full DP on candidate paths | O(m + H log H + R + m(P+Ep)) for the current sort-based candidate selector | O(V+E+K+mP), plus candidate-selection paths |
| Graph-aware banded DP | O(B + A + T) | O(V+E+A) |
| Combined k-mer + banded DP | O(m + H log H + R + B + A + T) | O(V+E+K+A), plus candidate-selection paths |

- Index construction includes enumerating `K` graph-walk k-mers; 2-bit rolling codes are constant-time updates, but copying each complete k-vertex occurrence path costs **O(kK)** time/occurrence-storage. `K` itself can grow exponentially with graph branching and k. The hard cap bounds materialized occurrences, not the number of different potential walks in the graph.
- The sort-based seed selector sorts up to H retained hits: **O(H log H)**. Its candidate paths are built from shortest source/sink extensions; path materialization and union construction are reflected in `R` and may be significant. Query rolling-code generation is O(m).
- If the constructed band has at most `w` query positions per vertex, `A=O(wV)`, `T=O(wE)`, and the conditional bound is **O(B + w(V+E))**. Our current depth-interval band has this property with at most `2w+1` positions per vertex (up to ends), so `w` is a radius rather than a full width.
- Worst-case candidate coverage can approach the full graph and bands can approach the full DP grid. Optimizations therefore do **not** improve the baseline's unconditional worst-case bound.
- The empirical benchmark uses `tracemalloc` to measure traced Python allocations; this is not RSS. It records per-read times with the same tracing instrumentation. Reference indexing is built once and reported separately. Full baseline scores used as the correctness oracle are not charged to optimized algorithm runtime.
- Even if a heuristic returns a valid source-to-sink path, that does **not** prove it found the optimal edit-distance score. `optimal_score_agreement` compares against exact DP; ground-truth path recovery is a separate metric (and multiple optimum paths can exist).
