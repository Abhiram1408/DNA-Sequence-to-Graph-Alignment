"""Index runtime and optional allocation replay have separate boundaries."""
import json

import pytest

from dag_align.cli import main
from dag_align.evaluation import ggbs


def collection(tmp_path):
    root = tmp_path / 'data'
    (root / 'graphs').mkdir(parents=True)
    (root / 'reads/short_match').mkdir(parents=True)
    (root / 'graphs/custom.gfa').write_text('S\t1\tTTACGTAA\n')
    (root / 'reads/short_match/custom_reads.fa').write_text('>1\nACGT\n')
    return root


@pytest.mark.parametrize('mode', ['full', 'batch_filtered'])
@pytest.mark.parametrize('profile', [False, True])
def test_construction_passes_and_report(tmp_path, monkeypatch, mode, profile):
    root = collection(tmp_path)
    real_index = ggbs.ReferenceKmerIndex
    calls = []
    clock = [0.0]
    monkeypatch.setattr(ggbs.time, 'perf_counter', lambda: clock[0])

    class ObservedIndex(real_index):
        def __init__(self, *args, **kwargs):
            traced = ggbs.tracemalloc.is_tracing()
            super().__init__(*args, **kwargs)
            calls.append((traced, self))
            clock[0] += 100.0 if traced else 7.0

        def candidates(self, *args, **kwargs):
            assert not ggbs.tracemalloc.is_tracing()
            assert self is calls[0][1]
            return super().candidates(*args, **kwargs)

    monkeypatch.setattr(ggbs, 'ReferenceKmerIndex', ObservedIndex)
    report = ggbs.run_dataset_validation(root, 'custom', tmp_path / 'out',
        workload='blind', k=3, index_mode=mode, profile_index_memory=profile)
    assert [traced for traced, _ in calls] == ([False, True] if profile else [False])
    index = report['index']
    assert index['construction_s'] == 7.0  # Excludes the 100-second simulated replay.
    assert index['measurement_version'] == 2
    assert index['construction_tracemalloc_enabled'] is False
    assert index['memory_measured'] is profile
    assert report['parameters']['profile_index_memory'] is profile
    if profile:
        assert index['peak_python_kib'] > 0
        assert index['memory_measurement'] == 'separate_tracemalloc_construction'
        assert calls[0][1].occurrences == calls[1][1].occurrences
    else:
        assert index['peak_python_kib'] is None
        assert index['memory_measurement'] == 'not_measured'
    assert report['alignments'][0]['score'] == 0
    assert not ggbs.tracemalloc.is_tracing()
    assert json.loads((tmp_path / 'out/report.json').read_text())['index'] == index


def test_replay_failure_stops_tracing(tmp_path, monkeypatch):
    root = collection(tmp_path)
    real_index = ggbs.ReferenceKmerIndex

    def build(*args, **kwargs):
        if ggbs.tracemalloc.is_tracing():
            raise ValueError('replay failed')
        return real_index(*args, **kwargs)

    monkeypatch.setattr(ggbs, 'ReferenceKmerIndex', build)
    with pytest.raises(ValueError, match='replay failed'):
        ggbs.run_dataset_validation(root, 'custom', tmp_path / 'out',
            workload='blind', k=3, profile_index_memory=True)
    assert not ggbs.tracemalloc.is_tracing()


def test_cli_memory_profiling_is_opt_in(tmp_path, capsys):
    root = collection(tmp_path)
    base = ['ggbs-validate', '--root', str(root), '--dataset', 'custom',
            '--workload', 'blind', '--k', '3']
    for enabled in (False, True):
        out = tmp_path / str(enabled)
        assert main(base + ['--output', str(out)] + (['--profile-index-memory'] if enabled else [])) == 0
        displayed = json.loads(capsys.readouterr().out)
        assert displayed['index']['memory_measured'] is enabled
        assert (displayed['index']['peak_python_kib'] is None) is (not enabled)


def test_oracle_reports_index_memory_not_measured(tmp_path, monkeypatch):
    root = collection(tmp_path)
    annotations = root / 'annotations/short_match'
    annotations.mkdir(parents=True)
    (annotations / 'custom_reads.json').write_text(json.dumps([{
        'name': 'annotation', 'sequence': 'ACGT', 'path': {'mapping': [{
            'position': {'node_id': '1', 'offset': 2},
            'edit': [{'from_length': 4, 'to_length': 4}]}]}}]))

    def unexpected(*args, **kwargs):
        raise AssertionError('Oracle validation must not construct an index')

    monkeypatch.setattr(ggbs, 'ReferenceKmerIndex', unexpected)
    report = ggbs.run_dataset_validation(root, 'custom', tmp_path / 'out',
                                        workload='oracle', profile_index_memory=True)
    assert report['index']['peak_python_kib'] is None
    assert report['index']['memory_measured'] is False
    assert report['index']['memory_measurement'] == 'not_measured'
    assert report['index']['construction_tracemalloc_enabled'] is None
