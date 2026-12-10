"""Batch seed filtering preserves lookup and exposes incomplete coverage."""
import json
import pytest
from dag_align.cli import main
from dag_align.indexing.reference import ReferenceKmerIndex
from dag_align.preprocessing.reference import Position, ReferenceTraversal, read_raw_gfa


def traversal(tmp_path, gfa):
    path = tmp_path / 'reference.gfa'
    path.write_text(gfa)
    return ReferenceTraversal(read_raw_gfa(path))


def test_filtered_lookup_matches_complete_index_across_branch_boundaries(tmp_path):
    graph = traversal(tmp_path, 'S\ta\tAC\nS\tb\tGT\nS\tc\tGA\n'
                      'L\ta\t+\tb\t+\t0M\nL\ta\t+\tc\t+\t0M\n')
    full = ReferenceKmerIndex(graph, k=3)
    batch = ['ACGT', 'ACGA', 'ACGT']
    filtered = ReferenceKmerIndex(graph, k=3, batch_sequences=iter(batch))
    assert filtered.occurrences == full.occurrences
    for query in batch:
        assert filtered.candidates(query) == full.candidates(query)
    assert filtered.occurrences[6] == [Position('a', 0), Position('a', 0)]
    assert filtered.scan_complete and not filtered.truncated
    assert filtered.starts_scanned == 6


def test_filter_reaches_late_segments_with_same_storage_budget(tmp_path):
    graph = traversal(tmp_path, 'S\tearly\tAAAAAA\nS\tlate\tCGTAC\n')
    full = ReferenceKmerIndex(graph, k=3, max_occurrences=1)
    filtered = ReferenceKmerIndex(graph, k=3, max_occurrences=1, batch_sequences=['GTA'])
    assert full.truncated and not full.scan_complete
    assert not full.candidates('GTA')[0]
    assert filtered.candidates('GTA')[0] == [Position('late', 1)]
    assert filtered.count == 1 and filtered.scan_complete and not filtered.truncated
    assert filtered.starts_scanned == 11 and filtered.walks_enumerated == 7
    assert filtered.limit_reason is None
    complete = ReferenceKmerIndex(graph, k=3)
    assert filtered.candidates('GTA') == complete.candidates('GTA')
    assert filtered.occurrences == {c: complete.occurrences[c] for c in filtered.query_codes}


def test_repeated_seeds_limit_and_exact_capacity(tmp_path):
    graph = traversal(tmp_path, 'S\tx\tAAAAA\n')
    filtered = ReferenceKmerIndex(graph, k=3, max_occurrences=2, batch_sequences=['AAAA'])
    assert filtered.query_codes == {0}
    assert filtered.count == 2 and filtered.truncated and not filtered.scan_complete
    assert filtered.limit_reason == 'stored_occurrence_limit_exceeded'
    assert filtered.candidates('AAA')[1]['index_truncated'] is True
    complete = ReferenceKmerIndex(graph, k=3, max_occurrences=3, batch_sequences=['AAAA'])
    assert complete.occurrences[0] == [Position('x', i) for i in range(3)]
    assert complete.scan_complete and not complete.truncated


@pytest.mark.parametrize('batch', [[], ['AC']])
def test_empty_seed_set(tmp_path, batch):
    graph = traversal(tmp_path, 'S\tx\tACGT\n')
    index = ReferenceKmerIndex(graph, k=3, batch_sequences=batch)
    assert index.count == 0 and index.query_codes == set()
    assert index.scan_complete and index.starts_scanned == 4


def test_cli_selected_batch_without_annotations(tmp_path, capsys):
    root = tmp_path / 'data'
    (root / 'graphs').mkdir(parents=True)
    (root / 'reads/short_match').mkdir(parents=True)
    (root / 'graphs/custom.gfa').write_text('S\tearly\tAAAAAA\nS\tlate\tCGTAC\n')
    (root / 'reads/short_match/custom_reads.fa').write_text('>1\nGTA\n>2\nAAAA\n')
    common = ['ggbs-validate', '--root', str(root), '--dataset', 'custom',
              '--workload', 'blind', '--read-ids', '1', '--k', '3', '--max-index-occurrences', '1']
    assert main(common + ['--output', str(tmp_path / 'full')]) == 0
    default = json.loads((tmp_path / 'full/report.json').read_text())
    assert default['parameters']['index_mode'] == 'full'
    assert default['index']['truncated']
    assert default['alignments'][0]['status'] == 'no_candidates'
    assert main(common + ['--index-mode', 'batch_filtered', '--output', str(tmp_path / 'batch')]) == 0
    report = json.loads((tmp_path / 'batch/report.json').read_text())
    assert report['index']['batch_distinct_kmers'] == 1
    assert report['index']['scan_complete'] and not report['index']['truncated']
    assert report['alignments'][0]['score'] == 0
    assert report['alignments'][0]['coordinates'][0]['segment'] == 'late'
    assert 'stored_occurrence_limit_exceeded' in capsys.readouterr().out


def test_filtered_cycle_walks_match_complete_index(tmp_path):
    graph = traversal(tmp_path, 'S\ta\tAC\nL\ta\t+\ta\t+\t0M\n')
    complete = ReferenceKmerIndex(graph, k=3)
    filtered = ReferenceKmerIndex(graph, k=3, batch_sequences=['CAC'])
    assert filtered.candidates('CAC') == complete.candidates('CAC')
    assert filtered.scan_complete and filtered.starts_scanned == 2
    assert filtered.count == 1 and filtered.walks_enumerated == 2
