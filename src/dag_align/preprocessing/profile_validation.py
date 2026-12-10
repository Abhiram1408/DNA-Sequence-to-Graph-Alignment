"""Independent checks of serialized profile DAGs, coordinates, and edit transcripts."""
from collections import Counter, deque
import hashlib
import json
import math
from pathlib import Path

from .reference import read_raw_gfa
from .sequence_io import read_sequences


def _require(condition, message):
    if not condition: raise ValueError(message)


def _distribution(values):
    values=sorted(values)
    if not values: return {'count':0}
    n=len(values)
    return {'count':n,'min':values[0],'max':values[-1],'mean':sum(values)/n,
            'median':(values[(n-1)//2]+values[n//2])/2,
            'p90':values[math.ceil(n*.9)-1],'p99':values[math.ceil(n*.99)-1]}


def validate_profile_dataset(directory: str | Path):
    """Validate files without using generation topology or sampling helpers.

    This proves transcript/path validity, not optimal alignment or uniqueness.
    """
    root=Path(directory); manifest=json.loads((root/'manifest.json').read_text()); config=manifest['configuration']
    ref=read_raw_gfa(root/'graph.gfa'); ref.require_supported()
    _require(len(ref.segments)==config['segments'],'Segment count mismatch')
    _require(sum(map(len,ref.segments.values()))==config['total_bases'],'Nucleotide budget mismatch')
    edges={(l.source,l.target) for l in ref.links}
    _require(len(edges)==len(ref.links),'Duplicate edges')
    succ={s:[] for s in ref.segments}; pred={s:[] for s in ref.segments}
    for a,b in edges: succ[a].append(b); pred[b].append(a)
    indeg={s:len(pred[s]) for s in ref.segments}; ready=deque(s for s,d in indeg.items() if d==0); order=[]
    while ready:
        v=ready.popleft(); order.append(v)
        for w in succ[v]:
            indeg[w]-=1
            if indeg[w]==0: ready.append(w)
    _require(len(order)==len(ref.segments),'Graph contains a directed cycle')
    seen=set(); components=0
    for s in ref.segments:
        if s in seen: continue
        components+=1; seen.add(s); todo=[s]
        while todo:
            v=todo.pop()
            for w in succ[v]+pred[v]:
                if w not in seen: seen.add(w); todo.append(w)
    _require(components==config['components'],'Component count mismatch')
    _require(max(map(len,succ.values()))<=config['alternatives'] and max(map(len,pred.values()))<=config['alternatives'], 'Degree cap exceeded')
    records={}; categories={}
    for category in ('short_match','short_err'):
        for read in read_sequences(root/f'{category}.fasta'):
            _require(read.read_id not in records,'Duplicate read ID')
            records[read.read_id]=read.sequence; categories[read.read_id]=category
    truth=json.loads((root/'truth.json').read_text())
    _require(truth.get('schema')=='profile_synthetic_truth_v1','Unknown truth schema')
    _require(len(records)==len(truth['reads'])==config['num_reads'],'Read count mismatch')
    _require(sum(c=='short_err' for c in categories.values())==round(config['num_reads']*config['error_fraction']),'Error category count mismatch')
    checked=set(); cross=Counter(); errors=Counter(); edit_hist={c:Counter() for c in ('short_match','short_err')}
    source_bases=Counter(); lengths={c:[] for c in edit_hist}
    for record in truth['reads']:
        rid=record['read_id']; category=record['category']
        _require(rid in records and rid not in checked,'Missing or repeated truth ID'); checked.add(rid)
        query=records[rid]
        _require(categories[rid]==category and record['sequence']==query,'FASTA/truth mismatch')
        coords=record['coordinates']; _require(len(coords)==config['read_length'],'Source length mismatch')
        source=[]; previous=None
        for c in coords:
            s=c['segment']; i=c['offset']
            _require(c['orientation']=='+' and s in ref.segments and isinstance(i,int) and 0<=i<len(ref.segments[s]),'Invalid coordinate')
            if previous:
                a,j=previous
                valid=(s==a and i==j+1) or (j==len(ref.segments[a])-1 and i==0 and (a,s) in edges)
                _require(valid,'Disconnected coordinate path')
            source.append(ref.segments[s][i]); previous=(s,i)
        source=''.join(source); _require(source==record['source_sequence'],'Source reconstruction mismatch')
        # Reconstruct from explicit edit payloads, without borrowing replacement
        # bases from the FASTA query being validated.
        edits=record['edit_operations']
        _require(''.join(e['op'] for e in edits)==record['operations'],'Edit summary mismatch')
        source_offset=0; rebuilt=[]
        for edit in edits:
            op=edit['op']
            _require(op in 'MXID','Unknown edit operation')
            if op in 'MXD': _require(source_offset<len(source),'Edit exceeds source')
            if op=='M': rebuilt.append(source[source_offset])
            if op in 'XI':
                base=edit.get('sequence','')
                _require(len(base)==1 and base in 'ACGT','Invalid edit payload')
                rebuilt.append(base)
            if op in 'MXD': source_offset+=1
        _require(source_offset==len(source) and ''.join(rebuilt)==query,'Edit reconstruction mismatch')
        i=j=cost=0
        for op in record['operations']:
            _require(op in 'MXID','Unknown edit operation')
            if op in 'MX':
                _require(i<len(source) and j<len(query),'Edit consumes beyond sequence')
                _require((source[i]==query[j])==(op=='M'),'Incorrect match/substitution')
                i+=1; j+=1
            elif op=='I':
                _require(j<len(query),'Insertion consumes beyond query'); j+=1
            else:
                _require(i<len(source),'Deletion consumes beyond source'); i+=1
            if op!='M': cost+=1; errors[op]+=1
        _require(i==len(source) and j==len(query),'Incomplete source/query consumption')
        _require(cost==record['edit_count'] and math.isclose(record['edit_rate_source'],cost/len(source)),'Edit cost mismatch')
        if category=='short_match': _require(cost==0 and query==source,'Non-exact short_match read')
        cross[category]+=int(len({c['segment'] for c in coords})>1)
        edit_hist[category][cost]+=1; source_bases[category]+=len(source); lengths[category].append(len(query))
    # Artifact hashes are checked after semantic checks, so corruption diagnostics
    # identify path/operation failures instead of merely reporting changed bytes.
    for name,digest in manifest['sha256'].items():
        _require(hashlib.sha256((root/name).read_bytes()).hexdigest()==digest,f'Artifact checksum mismatch: {name}')
    composition=Counter(b for seq in ref.segments.values() for b in seq)
    n=len(ref.segments); categories_count=Counter(categories.values())
    return {'validation':'passed','segments':n,'bases':sum(composition.values()),'edges':len(edges),'components':components,
            'sources':sum(not pred[s] for s in ref.segments),'sinks':sum(not succ[s] for s in ref.segments),
            'branching_vertices':sum(len(succ[s])>1 for s in ref.segments),'merging_vertices':sum(len(pred[s])>1 for s in ref.segments),
            'max_out_degree':max(map(len,succ.values())),'max_in_degree':max(map(len,pred.values())),
            'branching_fraction':sum(len(succ[s])>1 for s in ref.segments)/n,
            'segment_lengths':_distribution(list(map(len,ref.segments.values()))),
            'composition':dict(composition),'gc_fraction':(composition['G']+composition['C'])/sum(composition.values()),
            'reads':len(records),'category_counts':dict(categories_count),'cross_segment_counts':dict(cross),
            'cross_segment_fractions':{c:cross[c]/categories_count[c] if categories_count[c] else None for c in lengths},
            'read_lengths':{c:_distribution(v) for c,v in lengths.items()},
            'edit_counts':dict(errors),'edit_histograms':{c:dict(v) for c,v in edit_hist.items()},
            'short_err_realized_edit_rate':sum(errors.values())/source_bases['short_err'] if source_bases['short_err'] else None}
