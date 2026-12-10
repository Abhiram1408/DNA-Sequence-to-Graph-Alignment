"""Fixed-profile local-region benchmark; preparation is shared, never retimed per trial."""
from __future__ import annotations
import csv
from dataclasses import asdict
import hashlib
import json
import math
from pathlib import Path
import platform
import statistics
import time
import tracemalloc

from dag_align.algorithms.dp import align_dp, validate_result
from dag_align.algorithms.banded import align_banded
from dag_align.preprocessing.profile_validation import validate_profile_dataset
from dag_align.preprocessing.sequence_io import read_sequences
from dag_align.preprocessing.reference import Position, ReferenceTraversal, read_raw_gfa, extract_region
from .prepared_index import prepare_reference_index

ALGORITHMS = {'exact': 'source_region', 'kmer_exact': 'blind_candidates',
              'banded': 'source_region', 'kmer_banded': 'blind_candidates'}


def _checksums(root):
    result = {}
    for name in ('graph.gfa', 'short_match.fasta', 'short_err.fasta', 'truth.json', 'manifest.json'):
        h = hashlib.sha256()
        with (root / name).open('rb') as f:
            for block in iter(lambda: f.read(1048576), b''):
                h.update(block)
        result[name] = h.hexdigest()
    return result


def _csv(path, rows):
    with path.open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def _signature(region):
    return hashlib.sha256(json.dumps({
        'labels': region.graph.labels,
        'edges': {v: sorted(ws) for v, ws in region.graph.successors.items()},
        'coordinates': {v: asdict(c) for v, c in region.coordinates.items()},
    }, sort_keys=True).encode()).hexdigest()


def _contains_source(region, coordinates):
    frontier = set()
    for i, c in enumerate(coordinates):
        matches = {v for v, p in region.coordinates.items()
                   if (p.segment, p.offset, p.orientation) == (c['segment'], c['offset'], c['orientation'])}
        frontier = matches if i == 0 else matches & {w for v in frontier for w in region.graph.successors[v]}
        if not frontier:
            return False
    return bool(frontier)


def _align(regions, read, banded, width):
    """Only alignment/band construction/traceback; validation is outside this call."""
    results = []
    for region in regions:
        try:
            result = (align_banded(region.graph, read, width=width, mode='query_global_graph_local')
                      if banded else align_dp(region.graph, read, mode='query_global_graph_local'))
            results.append((result, ''))
        except (ValueError, RuntimeError, MemoryError) as exc:
            results.append((None, f'{type(exc).__name__}: {exc}'))
    return results


def aggregate(rows):
    """Aggregate raw observations, including failed/skipped requests in latency statistics."""
    times = [r['alignment_s'] for r in rows]
    pipeline = [r['pipeline_s'] for r in rows]
    completed = sum(r['status'] == 'completed' for r in rows)
    eligible = [r for r in rows if r['score_agreement'] != '']
    return dict(observations=len(rows), completed=completed,
                failed=sum(r['status'] == 'failed' for r in rows),
                skipped=sum(r['status'] == 'skipped' for r in rows),
                alignment_s=sum(times), mean_read_s=statistics.mean(times),
                median_read_s=statistics.median(times), min_read_s=min(times), max_read_s=max(times),
                p95_read_s=sorted(times)[math.ceil(.95 * len(times))-1],
                throughput_reads_s=completed / sum(times) if sum(times) else '',
                pipeline_s=sum(pipeline), pipeline_throughput_reads_s=completed / sum(pipeline) if sum(pipeline) else '',
                dp_states=sum(r['dp_states'] for r in rows), regions=sum(r['regions'] for r in rows),
                vertices=sum(r['vertices'] for r in rows), edges=sum(r['edges'] for r in rows),
                score_agreements=sum(r['score_agreement'] for r in eligible),
                score_comparisons=len(eligible),
                candidate_score_agreements=sum(r['candidate_score_agreements'] for r in rows),
                candidate_score_comparisons=sum(r['candidate_score_comparisons'] for r in rows))


def run_profile_benchmark(dataset, output, *, reads_per_category=20, repeats=3, k=15, width=32,
                          max_candidates=4, max_hits=20000, max_index_occurrences=250000,
                          flank=10, extra_bases=20, max_vertices=50000, profile_memory=True):
    if tracemalloc.is_tracing():
        raise RuntimeError('Timing requires tracemalloc disabled')
    if min(reads_per_category, repeats, max_candidates, max_hits, max_index_occurrences, max_vertices) < 1 or not 1 <= k <= 31 or min(width, flank, extra_bases) < 0:
        raise ValueError('Invalid benchmark parameters')
    dataset, output = Path(dataset).resolve(), Path(output).resolve()
    if output == dataset or dataset in output.parents:
        raise ValueError('Results must be outside the fixed dataset')
    if output.exists():
        raise ValueError('Results directory must not already exist')
    checksums = _checksums(dataset)
    validation = validate_profile_dataset(dataset)
    truth_doc = json.loads((dataset / 'truth.json').read_text())
    if truth_doc['schema'] != 'profile_synthetic_truth_v1':
        raise ValueError('Unsupported truth schema')
    selected = []
    for category in ('short_match', 'short_err'):
        reads = read_sequences(dataset / f'{category}.fasta')
        if len(reads) < reads_per_category:
            raise ValueError(f'Not enough {category} reads')
        selected.extend((category, r) for r in reads[:reads_per_category])
    keys = {(cat, r.read_id) for cat, r in selected}
    truth = {(t['category'], t['read_id']): t for t in truth_doc['reads'] if (t['category'], t['read_id']) in keys}
    del truth_doc
    index_error = ''; prepared = None
    try:
        prepared = prepare_reference_index(dataset / 'graph.gfa', k=k, index_mode='batch_filtered',
                    max_index_occurrences=max_index_occurrences, batch_sequences=[r.sequence for _, r in selected])
        traversal = prepared.index.traversal
    except (ValueError, RuntimeError, MemoryError) as exc:
        index_error = f'{type(exc).__name__}: {exc}'
        traversal = ReferenceTraversal(read_raw_gfa(dataset / 'graph.gfa'))
    cache = {}; region_records = []
    for category, read in selected:
        for workload in ('source_region', 'blind_candidates'):
            regions = []; errors = []; discovery_s = extraction_s = 0.; diagnostics = {}
            if workload == 'source_region':
                anchors = [Position(**truth[(category, read.read_id)]['coordinates'][0])]
            elif index_error:
                anchors = []; errors.append(index_error)
            else:
                start = time.perf_counter()
                try:
                    anchors, diagnostics = prepared.index.candidates(read.sequence, max_candidates=max_candidates, max_hits=max_hits)
                except (ValueError, RuntimeError, MemoryError) as exc:
                    anchors = []; errors.append(f'{type(exc).__name__}: {exc}')
                discovery_s = time.perf_counter() - start
            for anchor in anchors:
                start = time.perf_counter()
                try:
                    region = extract_region(traversal, traversal.upstream_starts(anchor, flank),
                            max(len(read.sequence), len(truth[(category, read.read_id)]['source_sequence'])) + 2*flank + extra_bases
                            if workload == 'source_region' else len(read.sequence) + 2*flank + extra_bases,
                            max_vertices=max_vertices)
                    regions.append(region)
                except (ValueError, RuntimeError, MemoryError) as exc:
                    errors.append(f'{type(exc).__name__}: {exc}')
                extraction_s += time.perf_counter() - start
            if workload == 'source_region' and regions:
                if not _contains_source(regions[0], truth[(category, read.read_id)]['coordinates']):
                    errors.append('source_path_not_contained')
            signatures = [_signature(r) for r in regions]
            record = dict(category=category, read_id=read.read_id, workload=workload,
                          region_ids=signatures, discovery_s=discovery_s, extraction_s=extraction_s,
                          diagnostics=diagnostics, errors=errors,
                          regions=[dict(id=s, metadata=r.metadata, vertices=r.graph.vertex_count,
                                        edges=r.graph.edge_count) for r, s in zip(regions, signatures)])
            region_records.append(record)
            cache[(category, read.read_id, workload)] = (regions, record)
    rows = []; candidates = []; memory = []; expected = {}
    for trial in range(1, repeats+1):
        for algorithm, workload in ALGORITHMS.items():
            for category, read in selected:
                regions, prep = cache[(category, read.read_id, workload)]
                assert not tracemalloc.is_tracing()
                start = time.perf_counter()
                results = _align(regions, read, 'banded' in algorithm, width)
                elapsed = time.perf_counter() - start
                scores = []; states = 0; errors = list(prep['errors']); comparisons = agreements = 0
                for n, (region, (result, error)) in enumerate(zip(regions, results)):
                    valid = result is not None and result.status == 'ok' and validate_result(region.graph, read, result)
                    if result is not None:
                        states += result.dp_states
                    if not valid:
                        errors.append(error or (result.status if result else 'alignment_failed'))
                    else:
                        scores.append(result.score)
                    key = (trial, category, read.read_id, workload, n)
                    if 'banded' not in algorithm:
                        expected[key] = result.score if valid else None
                    baseline = expected.get(key)
                    agreement = int(valid and result.score == baseline) if baseline is not None else ''
                    if agreement != '': comparisons += 1; agreements += agreement
                    candidates.append(dict(trial=trial, algorithm=algorithm, category=category, read_id=read.read_id,
                         workload=workload, candidate=n, region_id=prep['region_ids'][n],
                         score=result.score if result else '', exact_score=baseline if baseline is not None else '',
                         score_agreement=agreement, valid=valid, error=error,
                         dp_states=result.dp_states if result else 0))
                status = 'failed' if errors else 'completed' if scores else 'skipped'
                exact = [expected.get((trial, category, read.read_id, workload, n)) for n in range(len(regions))]
                baseline = min(exact) if exact and all(x is not None for x in exact) else None
                best = min(scores) if scores else None
                rows.append(dict(trial=trial, algorithm=algorithm, workload=workload, category=category,
                    read_id=read.read_id, status=status, error='; '.join(errors) or ('no_candidates' if not regions else ''),
                    score=best if best is not None else '', exact_score=baseline if baseline is not None else '',
                    score_agreement=int(status == 'completed' and best == baseline) if baseline is not None else '',
                    candidate_score_agreements=agreements, candidate_score_comparisons=comparisons,
                    alignment_s=elapsed, discovery_s=prep['discovery_s'], extraction_s=prep['extraction_s'],
                    pipeline_s=elapsed+prep['discovery_s']+prep['extraction_s'], index_construction_s=0.,
                    dp_states=states, regions=len(results), vertices=sum(r.graph.vertex_count for r in regions),
                    edges=sum(r.graph.edge_count for r in regions), region_ids=json.dumps(prep['region_ids'])))
    if profile_memory:
        for algorithm, workload in ALGORITHMS.items():
            for category, read in selected:
                regions, prep = cache[(category, read.read_id, workload)]
                tracemalloc.start()
                try:
                    results = _align(regions, read, 'banded' in algorithm, width)
                    _, peak = tracemalloc.get_traced_memory()
                finally:
                    tracemalloc.stop()
                observed = [x.score if x and x.status == 'ok' else None for x, _ in results]
                reference = [r['score'] if r['valid'] else None for r in candidates if r['trial']==1 and
                             r['algorithm']==algorithm and r['category']==category and r['read_id']==read.read_id]
                memory.append(dict(algorithm=algorithm, workload=workload, category=category, read_id=read.read_id,
                    peak_python_bytes=peak if regions else '', status='measured' if regions else 'not_measured_no_regions',
                    replay_score_consistent=observed == reference))
                del results
    else:
        memory = [dict(algorithm=a, workload=w, category='', read_id='', peak_python_bytes='',
                       status='not_measured_disabled', replay_score_consistent='') for a,w in ALGORITHMS.items()]
    for regions, prep in cache.values():
        assert [_signature(r) for r in regions] == prep['region_ids'], 'Region changed'
    if prepared:
        prepared.validate({'sha256': checksums['graph.gfa']}, k=k, mode='batch_filtered',
                          max_occurrences=max_index_occurrences, sequences=[r.sequence for _, r in selected])
    assert _checksums(dataset) == checksums, 'Input dataset changed'
    runs = []; summaries = []
    for a,w in ALGORITHMS.items():
        group = [r for r in rows if r['algorithm']==a]
        peaks = [r['peak_python_bytes'] for r in memory if r['algorithm']==a and r['peak_python_bytes']!='']
        shared_discovery = sum(r['discovery_s'] for r in region_records if r['workload']==w)
        shared_extraction = sum(r['extraction_s'] for r in region_records if r['workload']==w)
        total_measured = sum(r['alignment_s'] for r in group) + shared_discovery + shared_extraction
        summaries.append(dict(algorithm=a, workload=w, **aggregate(group),
                              shared_discovery_s=shared_discovery, shared_extraction_s=shared_extraction,
                              total_measured_processing_s=total_measured,
                              peak_python_bytes=max(peaks) if peaks else ''))
        for trial in range(1,repeats+1):
            runs.append(dict(algorithm=a, workload=w, trial=trial,
                             **aggregate([r for r in group if r['trial']==trial])))
    config = dict(dataset=str(dataset), input_sha256=checksums, validation=validation,
        python=platform.python_version(), selected_reads=[dict(category=c,read_id=r.read_id) for c,r in selected],
        parameters=dict(reads_per_category=reads_per_category,repeats=repeats,k=k,width=width,
            max_candidates=max_candidates,max_hits=max_hits,max_index_occurrences=max_index_occurrences,
            flank=flank,extra_bases=extra_bases,max_vertices=max_vertices,profile_memory=profile_memory,
            mode='query_global_graph_local',index_mode='batch_filtered'),
        shared=dict(index_construction_s=prepared.construction_s if prepared else None,index_error=index_error,
            occurrences=prepared.index.count if prepared else None,scan_complete=prepared.index.scan_complete if prepared else False,
            discovery_s=sum(r['discovery_s'] for r in region_records),
            extraction_s=sum(r['extraction_s'] for r in region_records)),
        actual_unique_measured_processing_s=sum(r['alignment_s'] for r in rows)+sum(r['discovery_s']+r['extraction_s'] for r in region_records)+(prepared.construction_s if prepared else 0),
        timing_definitions=dict(alignment='Untraced perf_counter; alignment, band construction and traceback; validation excluded.',
            total_measured_processing='Summary alignment total plus preparation once for that workload; excludes shared index; shared preparation is attributed to each algorithm and must not be summed across algorithms.',
            pipeline='Attributed alignment + shared per-read discovery/extraction. Preparation executed once, reused across algorithms/trials. Do not sum attributed pipeline totals across configurations.',
            index='One shared construction; excludes reference loading/fingerprinting. Per-read index cost is zero.',
            extraction='Includes upstream starts and extractor built-in coordinate validation.',
            memory='Separate single alignment replay per read/configuration; new traced Python allocations only, excludes resident graph/index/truth and is NOT RSS.',
            p95='Nearest-rank percentile; latency includes all requests; throughput counts completed reads.',
            comparison='Source-containing direct regions and blind-discovered regions are different workloads; no equivalent whole-reference search ranking.',
            order='Fixed algorithm order; no warmup; three repetitions by default.'),
        regions=region_records)
    output.mkdir(parents=True)
    for name, records in [('per_read', rows), ('summary', summaries), ('runs', runs), ('memory', memory), ('candidate_alignments', candidates)]:
        if records: _csv(output / f'{name}.csv', records)
    (output / 'benchmark_config.json').write_text(json.dumps(config, indent=2)+'\n')
    return summaries
