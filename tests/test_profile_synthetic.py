import json
from pathlib import Path

import pytest

from dag_align.cli import main
from dag_align.preprocessing.profile_synthetic import ProfileConfig, PROFILES, generate_profile, write_profile_dataset
from dag_align.preprocessing.profile_validation import validate_profile_dataset


@pytest.mark.parametrize('family', PROFILES)
def test_families_roundtrip_and_counts(tmp_path, family):
    out=tmp_path/family
    manifest=write_profile_dataset(out,ProfileConfig(family,segments=100,total_bases=4000,num_reads=20,seed=19))
    stats=manifest['statistics']
    assert stats['validation']=='passed'
    assert stats['segments']==100 and stats['bases']==4000 and stats['reads']==20
    assert stats['category_counts']=={'short_match':10,'short_err':10}
    assert stats['components']==(8 if family=='ecoli_k12' else 1)
    assert sum(stats['cross_segment_counts'].values())>0
    assert stats['read_lengths']['short_match']['min']==stats['read_lengths']['short_match']['max']==100
    assert validate_profile_dataset(out)==stats


def test_reproducible_artifacts_and_config_overrides(tmp_path):
    c=ProfileConfig('mhc_57',segments=60,total_bases=2400,num_reads=12,seed=91,
                    branch_probability=1,alternatives=2,gc=1,repeat_fraction=0,tandem_fraction=0)
    a=tmp_path/'a'; b=tmp_path/'b'
    write_profile_dataset(a,c); write_profile_dataset(b,c)
    assert {p.name:p.read_bytes() for p in a.iterdir()}=={p.name:p.read_bytes() for p in b.iterdir()}
    assert set(''.join(generate_profile(c)[1].values()))<=set('CG')
    with pytest.raises(ValueError,match='already exist'): write_profile_dataset(a,c)


def test_all_edit_types_and_boundary_sampling(tmp_path):
    out=tmp_path/'edits'
    manifest=write_profile_dataset(out,ProfileConfig('yeast',segments=80,total_bases=2000,
        num_reads=30,error_fraction=1,error_rate=.2,seed=7))
    stats=manifest['statistics']
    assert all(stats['edit_counts'].get(op,0)>0 for op in 'XID')
    assert stats['cross_segment_counts']['short_err']>0
    assert stats['short_err_realized_edit_rate']>0


@pytest.mark.parametrize('kwargs,match', [
    ({'segments':0},'positive'), ({'total_bases':2},'one base'),
    ({'components':501},'components'), ({'alternatives':20},'alternatives'),
    ({'gc':1.1},'gc'), ({'branch_spacing_bases':1},'spacing'),
    ({'segments':1,'total_bases':10,'components':1},'No path'),
    ({'segments':100,'total_bases':100,'branch_probability':1},'minimum'),
])
def test_invalid_or_infeasible_configs(kwargs, match):
    with pytest.raises(ValueError,match=match): generate_profile(ProfileConfig('ebola',**kwargs))


def test_no_output_on_infeasible_request(tmp_path):
    out=tmp_path/'bad'
    with pytest.raises(ValueError,match='No path'):
        write_profile_dataset(out,ProfileConfig('ebola',segments=1,total_bases=10))
    assert not out.exists()


@pytest.mark.parametrize('corruption', ['cycle','coordinate','transition','operation','source','payload'])
def test_independent_validator_rejects_corruption(tmp_path,corruption):
    out=tmp_path/'dataset'
    write_profile_dataset(out,ProfileConfig('yeast',segments=30,total_bases=600,num_reads=10,seed=8))
    if corruption=='cycle':
        with (out/'graph.gfa').open('a') as f: f.write('L\ts30\t+\ts1\t+\t0M\n')
    else:
        path=out/'truth.json'; truth=json.loads(path.read_text()); record=truth['reads'][0]
        if corruption=='coordinate': record['coordinates'][0]['offset']=-1
        if corruption=='transition': record['coordinates'][1]=dict(record['coordinates'][0])
        if corruption=='operation': record['operations']='X'+record['operations'][1:]
        if corruption=='payload':
            record['edit_operations'][0]={'op':'I','sequence':'N'}
            record['operations']='I'+record['operations'][1:]
        if corruption=='source': record['source_sequence']='A' if record['source_sequence']!='A' else 'T'
        path.write_text(json.dumps(truth))
    with pytest.raises(ValueError): validate_profile_dataset(out)


def test_branching_events_are_separated_by_at_least_15_bases():
    _,segments,links,_,_,_=generate_profile(ProfileConfig('sars_cov2',segments=100,total_bases=1000,num_reads=2,branch_probability=1))
    succ={s:[] for s in segments}
    for a,b in links: succ[a].append(b)
    # Independent shortest-distance propagation since a branching event.
    distance={s:float('inf') for s in segments}
    for s in segments:
        if len(succ[s])>1:
            assert distance[s]>=15
            distance[s]=0
        for w in succ[s]: distance[w]=min(distance[w],distance[s]+len(segments[w]))


def test_cli_config_and_raw_protection(tmp_path,capsys):
    cfg=tmp_path/'options.json'; cfg.write_text(json.dumps({'segments':30,'total_bases':1000,'num_reads':6,'branch_probability':0}))
    out=tmp_path/'generated'
    assert main(['generate-profile','--family','ebola','--config',str(cfg),'--output',str(out)])==0
    report=json.loads(capsys.readouterr().out)
    assert report['validation']=='passed' and report['edges']==29
    with pytest.raises(ValueError,match='raw dataset'):
        write_profile_dataset(tmp_path/'raw'/'new',ProfileConfig('ebola'))
