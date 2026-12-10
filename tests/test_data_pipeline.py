import json
import pytest
from dag_align.graph import SequenceDAG
from dag_align.models import SequenceRead
from dag_align.preprocessing.gfa import write_gfa,read_gfa
from dag_align.preprocessing.sequence_io import write_fasta,read_sequences
from dag_align.preprocessing.synthetic import SyntheticConfig, generate_synthetic,write_synthetic_dataset
from dag_align.algorithms.dp import align_dp,validate_result
from dag_align.evaluation.benchmark import run_benchmark


def test_gfa_round_trip(tmp_path):
    g=SequenceDAG()
    g.add_vertex("x","A")
    g.add_vertex("y","C")
    g.add_edge("x","y")
    write_gfa(g,tmp_path/"graph.gfa")
    loaded=read_gfa(tmp_path/"graph.gfa")
    assert loaded.labels==g.labels
    assert loaded.edge_count==g.edge_count


def test_multibase_segment_expansion(tmp_path):
    f=tmp_path/"g.gfa"
    f.write_text("S\talpha\tAC\nS\tbeta\tTG\nL\talpha\t+\tbeta\t+\t0M\n")
    g=read_gfa(f)
    assert g.vertex_count==4
    assert g.spell(next(g.enumerate_paths()))=="ACTG"


def test_unsupported_gfa_orientation(tmp_path):
    f=tmp_path/"g.gfa"
    f.write_text("S\ta\tA\nS\tb\tC\nL\ta\t-\tb\t+\t0M\n")
    with pytest.raises(ValueError,match="only"):
        read_gfa(f)


def test_sequence_io(tmp_path):
    reads=[SequenceRead("r1","ACGT"),SequenceRead("r2","TTTT")]
    write_fasta(reads,tmp_path/"reads.fasta")
    assert read_sequences(tmp_path/"reads.fasta")==reads
    (tmp_path/"reads.fastq").write_text("@test\nACGT\n+\n!!!!\n")
    assert read_sequences(tmp_path/"reads.fastq")[0].quality=="!!!!"


def test_synthetic_reproducible_and_path_ground_truth(tmp_path):
    config=SyntheticConfig(reference_length=35,variation_sites=5,num_reads=6,seed=13)
    g, reads, truth=generate_synthetic(config)
    g2,reads2,truth2=generate_synthetic(config)
    assert g.labels==g2.labels and reads==reads2 and truth==truth2
    for read in reads:
        assert g.validate_path(truth[read.read_id])
        assert validate_result(g,read,align_dp(g,read))
    files=write_synthetic_dataset(tmp_path,config)
    reread=read_gfa(files["graph"])
    assert reread.labels==g.labels
    assert json.loads((tmp_path/"truth.json").read_text())==truth


def test_small_benchmark_writes_scores_and_metrics(tmp_path):
    g,reads,truth=generate_synthetic(SyntheticConfig(reference_length=15,variation_sites=3,num_reads=3,seed=99))
    report=run_benchmark(g,reads,tmp_path/"report",repeats=2,k=3,width=5,max_candidates=10,truth=truth,plots=False)
    assert len(report["summary"])==4
    assert report["summary"][0]["algorithm"]=="baseline"
    assert report["summary"][0]["optimal_score_agreement_rate"]==1
    assert (tmp_path/"report"/"raw_results.csv").exists()
    assert (tmp_path/"report"/"summary.csv").exists()
    assert (tmp_path/"report"/"summary.json").exists()
