import csv
import json
import tracemalloc
import pytest
from dag_align.evaluation import profile_benchmark as bench
from dag_align.preprocessing.profile_synthetic import ProfileConfig, write_profile_dataset
from dag_align.models import AlignmentResult

@pytest.fixture
def dataset(tmp_path):
    path = tmp_path / 'input'
    write_profile_dataset(path, ProfileConfig('ebola', segments=20, num_reads=4, seed=3))
    return path

def load(output, name):
    return list(csv.DictReader((output / f'{name}.csv').open()))

def test_shared_workloads_and_measurement_replays(dataset, tmp_path, monkeypatch):
    original = bench._align
    calls = []; builds = []
    prepare = bench.prepare_reference_index
    def build(*a, **kw):
        assert not tracemalloc.is_tracing()
        builds.append(1)
        return prepare(*a, **kw)
    def align(regions, read, banded, width):
        calls.append((tracemalloc.is_tracing(), read.read_id, tuple(id(r) for r in regions), banded))
        return original(regions, read, banded, width)
    monkeypatch.setattr(bench, 'prepare_reference_index', build)
    monkeypatch.setattr(bench, '_align', align)
    out = tmp_path / 'out'
    summary = bench.run_profile_benchmark(dataset, out, reads_per_category=1)
    raw = load(out, 'per_read')
    assert len(builds) == 1 and len(raw) == 24
    assert sum(not c[0] for c in calls) == 24
    assert sum(c[0] for c in calls) == 8
    assert not tracemalloc.is_tracing()
    for a, b in [('exact', 'banded'), ('kmer_exact', 'kmer_banded')]:
        for read in {r['read_id'] for r in raw}:
            matched = [r for r in raw if r['read_id']==read and r['algorithm'] in (a,b)]
            assert len({r['region_ids'] for r in matched}) == 1
            assert all(float(r['index_construction_s']) == 0 for r in matched)
    for s in summary:
        group = [r for r in raw if r['algorithm']==s['algorithm']]
        assert s['alignment_s'] == pytest.approx(sum(float(r['alignment_s']) for r in group))
        assert s['dp_states'] == sum(int(r['dp_states']) for r in group)
        assert s['pipeline_s'] == pytest.approx(sum(float(r['pipeline_s']) for r in group))
        assert s['throughput_reads_s'] == pytest.approx(s['completed']/s['alignment_s'])
    assert all(r['replay_score_consistent']=='True' for r in load(out,'memory'))
    assert json.loads((out/'benchmark_config.json').read_text())['input_sha256'] == bench._checksums(dataset)
    for _, read, regions, banded in calls:
        assert any(c[1]==read and c[2]==regions and c[3]!=banded for c in calls)

def test_failures_skips_and_score_differences(dataset, tmp_path, monkeypatch):
    original = bench.align_banded
    def failed(graph, read, **kwargs):
        if read.read_id == '1':
            return AlignmentResult(read.read_id, 'banded', None, status='no_alignment')
        return original(graph, read, **kwargs)
    monkeypatch.setattr(bench, 'align_banded', failed)
    out = tmp_path/'failed'
    bench.run_profile_benchmark(dataset, out, reads_per_category=1, repeats=1, profile_memory=False)
    raw=load(out,'per_read')
    assert len(raw)==8
    assert all(r['status']=='failed' and r['score_agreement']=='0' for r in raw if r['read_id']=='1' and 'banded' in r['algorithm'])
    from dag_align.indexing.reference import ReferenceKmerIndex
    monkeypatch.setattr(ReferenceKmerIndex, 'candidates', lambda *a, **kw: ([], {}))
    out=tmp_path/'skipped'
    bench.run_profile_benchmark(dataset,out,reads_per_category=1,repeats=1,profile_memory=False)
    assert all(r['status']=='skipped' and r['score']=='' for r in load(out,'per_read') if r['algorithm'].startswith('kmer'))
    assert all(r['peak_python_bytes']=='' for r in load(out,'memory'))

def test_extraction_limit_and_index_failure_record_every_request(dataset,tmp_path):
    for options in ({'max_vertices':1}, {'max_index_occurrences':1}):
        out=tmp_path/next(iter(options))
        bench.run_profile_benchmark(dataset,out,reads_per_category=1,repeats=1,profile_memory=False,**options)
        rows=load(out,'per_read')
        assert len(rows)==8
        assert all(r['status']=='failed' for r in rows if r['algorithm'].startswith('kmer'))

def test_reject_tracing_and_existing_output(dataset,tmp_path):
    tracemalloc.start()
    try:
        with pytest.raises(RuntimeError,match='tracemalloc'):
            bench.run_profile_benchmark(dataset,tmp_path/'out')
    finally:
        tracemalloc.stop()
    with pytest.raises(ValueError,match='already exist'):
        bench.run_profile_benchmark(dataset,tmp_path)

def test_aggregation_known_values():
    rows=[]
    for t,status,agreement in [(1.,'completed',1),(2.,'failed',0),(7.,'skipped','')]:
        rows.append(dict(alignment_s=t,pipeline_s=t+.5,status=status,score_agreement=agreement,
                         dp_states=10,regions=1,vertices=4,edges=3,
                         candidate_score_agreements=0,candidate_score_comparisons=1))
    a=bench.aggregate(rows)
    assert a['alignment_s']==10 and a['pipeline_s']==11.5
    assert a['median_read_s']==2 and a['p95_read_s']==7
    assert a['min_read_s']==1 and a['max_read_s']==7
    assert a['throughput_reads_s']==.1
    assert (a['completed'],a['failed'],a['skipped'])==(1,1,1)
    assert a['score_agreements']==1 and a['score_comparisons']==2


def test_narrow_band_scores_are_not_assumed_exact(dataset,tmp_path):
    out=tmp_path/'narrow'
    bench.run_profile_benchmark(dataset,out,reads_per_category=1,repeats=1,width=0,profile_memory=False)
    raw=load(out,'per_read')
    differences=[r for r in raw if 'banded' in r['algorithm'] and r['score_agreement']=='0']
    assert differences
    for r in differences:
        assert r['status']!='completed' or r['score']!=r['exact_score']


def test_cli_options():
    from dag_align.cli import build_parser
    args=build_parser().parse_args(['benchmark-profile','--dataset','input','--output','out'])
    assert args.repeats==3 and args.k==15 and args.width==32
    assert args.max_hits==20000 and args.max_candidates==4 and args.max_vertices==50000
