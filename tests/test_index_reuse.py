"""Prepared indexes are reusable only for compatible, completely covered inputs."""
import copy

import pytest

from dag_align.evaluation import ggbs, prepared_index as preparation


def collection(tmp_path):
    root = tmp_path / 'data'
    (root / 'graphs').mkdir(parents=True)
    (root / 'reads/short_match').mkdir(parents=True)
    graph = root / 'graphs/custom.gfa'
    graph.write_text('S\t1\tTTAC\nS\t2\tGTAA\nL\t1\t+\t2\t+\t0M\n')
    (root / 'reads/short_match/custom_reads.fa').write_text('>1\nACGT\n>2\nTTAC\n')
    return root, graph


def prepare(graph, mode='batch_filtered', **kwargs):
    return ggbs.prepare_reference_index(graph, k=3, index_mode=mode,
        batch_sequences=['ACGT'], **kwargs)


def run(root, out, prepared, **kwargs):
    options = dict(workload='blind', k=3, read_ids=['1'], index_mode=prepared.mode,
                   prepared_index=prepared)
    options.update(kwargs)
    return ggbs.run_dataset_validation(root, 'custom', out, **options)


@pytest.mark.parametrize('mode', ['full', 'batch_filtered'])
def test_same_index_and_reference_across_aligners_and_repeats(tmp_path, monkeypatch, mode):
    root, graph = collection(tmp_path)
    prepared = prepare(graph, mode, profile_index_memory=True)
    contents = copy.deepcopy(prepared.index.occurrences)
    calls = []
    original = prepared.index.candidates

    def candidates(*args, **kwargs):
        calls.append(prepared.index)
        return original(*args, **kwargs)

    monkeypatch.setattr(prepared.index, 'candidates', candidates)

    def forbidden(*args, **kwargs):
        raise AssertionError('Prepared validation must not reconstruct reference/index')

    monkeypatch.setattr(ggbs, 'ReferenceKmerIndex', forbidden)
    monkeypatch.setattr(ggbs, 'read_raw_gfa', forbidden)
    monkeypatch.setattr(ggbs, 'ReferenceTraversal', forbidden)
    reports = [run(root, tmp_path / f'run{i}', prepared, algorithm=algo, band_width=4)
               for i, algo in enumerate(['exact', 'banded', 'exact'])]
    assert calls == [prepared.index] * 3
    for report in reports:
        row = report['alignments'][0]
        assert row['score'] == 0
        assert row['candidate_selection'] == reports[0]['alignments'][0]['candidate_selection']
        assert row['coordinates'] == reports[0]['alignments'][0]['coordinates']
        assert report['index']['reused']
        assert report['index']['construction_s'] == 0
        assert report['index']['peak_python_kib'] is None
        assert report['index']['memory_measured'] is False
        shared = report['index']['shared_preparation']
        assert shared['construction_s'] == prepared.construction_s
        assert shared['peak_python_kib'] == prepared.peak_python_kib > 0
        assert shared['cost_scope'] == 'shared_once_not_per_validation'
    assert prepared.index.occurrences == contents
    assert preparation._integrity(prepared.index) == prepared.integrity


@pytest.mark.parametrize('options,match', [
    ({'k': 4}, 'k, mode, or occurrence limit'),
    ({'index_mode': 'full'}, 'k, mode, or occurrence limit'),
    ({'max_index_occurrences': 99}, 'k, mode, or occurrence limit'),
    ({'read_ids': ['2']}, 'query-seed coverage'),
    ({'workload': 'oracle'}, 'blind validation'),
    ({'profile_index_memory': True}, 'during preparation'),
])
def test_incompatible_requests_rejected(tmp_path, options, match):
    root, graph = collection(tmp_path)
    prepared = prepare(graph)
    with pytest.raises(ValueError, match=match):
        run(root, tmp_path / 'out', prepared, **options)


def test_reference_identity_and_mutation_rejected(tmp_path):
    root, graph = collection(tmp_path)
    prepared = prepare(graph)
    original = graph.read_text()
    graph.write_text(original.replace('TTAC', 'AAAC'))
    with pytest.raises(ValueError, match='reference identity'):
        run(root, tmp_path / 'changed_source', prepared)
    graph.write_text(original)
    prepared.reference.segments['1'] = 'AAAC'
    with pytest.raises(ValueError, match='contents changed'):
        run(root, tmp_path / 'changed_object', prepared)


def test_incomplete_and_modified_indexes_rejected(tmp_path):
    root, graph = collection(tmp_path)
    with pytest.raises(ValueError, match='incomplete'):
        prepare(graph, max_index_occurrences=1)
    prepared = prepare(graph)
    prepared.index.scan_complete = False
    with pytest.raises(ValueError, match='incomplete'):
        run(root, tmp_path / 'incomplete', prepared)
    prepared.index.scan_complete = True
    prepared.index.occurrences.clear()
    with pytest.raises(ValueError, match='contents changed'):
        run(root, tmp_path / 'modified', prepared)


def test_seed_subset_and_full_index_accept_new_batches(tmp_path):
    root, graph = collection(tmp_path)
    batch = ggbs.prepare_reference_index(graph, k=3, index_mode='batch_filtered',
                                       batch_sequences=['ACGT', 'TTAC'])
    assert run(root, tmp_path / 'subset', batch)['alignments'][0]['score'] == 0
    full = prepare(graph, 'full')
    assert run(root, tmp_path / 'new_batch', full, read_ids=['2'])['alignments'][0]['score'] == 0


def test_preparation_measurement_and_batch_requirement(tmp_path, monkeypatch):
    root, graph = collection(tmp_path)
    real = preparation.ReferenceKmerIndex
    calls = []
    def observed(*args, **kwargs):
        calls.append(preparation.tracemalloc.is_tracing())
        return real(*args, **kwargs)
    monkeypatch.setattr(preparation, 'ReferenceKmerIndex', observed)
    prepared = prepare(graph)
    assert calls == [False] and prepared.peak_python_kib is None
    assert not preparation.tracemalloc.is_tracing()
    with pytest.raises(ValueError, match='requires batch sequences'):
        ggbs.prepare_reference_index(graph, index_mode='batch_filtered')
    report = run(root, tmp_path / 'out', prepared)
    assert report['index']['shared_preparation']['peak_python_kib'] is None
