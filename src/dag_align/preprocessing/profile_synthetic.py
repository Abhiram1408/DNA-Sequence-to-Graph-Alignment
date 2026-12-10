"""Small, reproducible GGBS-inspired segment DAGs; no alignment/index dependency."""
from __future__ import annotations

from bisect import bisect_right
from dataclasses import asdict, dataclass, replace
import hashlib
import json
import math
from pathlib import Path
import random

from dag_align.models import SequenceRead
from .sequence_io import write_fasta

# These are deliberately rescaled design profiles, not fits to biological genomes.
PROFILES = {
    'ebola': dict(bases_per_segment=32, gc=.41207, branch_probability=.08, alternatives=2,
                  components=1, short_fraction=0., length_sigma=1.0, repeat_fraction=0., repeat_copies=1, tandem_fraction=0.),
    'c490': dict(bases_per_segment=40, gc=.53712, branch_probability=.18, alternatives=2,
                 components=1, short_fraction=.05, length_sigma=1.1, repeat_fraction=.65, repeat_copies=2, tandem_fraction=.01),
    'ecoli_k12': dict(bases_per_segment=48, gc=.50170, branch_probability=.12, alternatives=3,
                      components=8, short_fraction=.05, length_sigma=1.7, repeat_fraction=.05, repeat_copies=3, tandem_fraction=.005),
    'mhc_57': dict(bases_per_segment=32, gc=.44646, branch_probability=.55, alternatives=3,
                   components=1, short_fraction=.20, length_sigma=1.6, repeat_fraction=.45, repeat_copies=20, tandem_fraction=.12),
    'sars_cov2': dict(bases_per_segment=6, gc=.39829, branch_probability=.80, alternatives=4,
                      components=1, short_fraction=.85, length_sigma=1.0, repeat_fraction=.10, repeat_copies=3, tandem_fraction=.02),
    'yeast': dict(bases_per_segment=20, gc=.38558, branch_probability=.50, alternatives=2,
                  components=1, short_fraction=.75, length_sigma=1.4, repeat_fraction=.04, repeat_copies=3, tandem_fraction=.04),
}


@dataclass(frozen=True)
class ProfileConfig:
    family: str
    segments: int = 500
    total_bases: int | None = None
    num_reads: int = 100
    read_length: int = 100
    error_fraction: float = .5
    error_rate: float = .02
    substitution_fraction: float = .5
    insertion_fraction: float = .25
    seed: int = 42
    branch_probability: float | None = None
    alternatives: int | None = None
    components: int | None = None
    gc: float | None = None
    short_fraction: float | None = None
    length_sigma: float | None = None
    repeat_fraction: float | None = None
    repeat_copies: int | None = None
    tandem_fraction: float | None = None
    branch_spacing_bases: int = 15

    def resolved(self):
        if self.family not in PROFILES:
            raise ValueError(f'Unknown family; choose from {sorted(PROFILES)}')
        p = PROFILES[self.family]
        c = replace(self, **{k: p[k] for k in p if k != 'bases_per_segment' and getattr(self, k) is None},
                    total_bases=self.total_bases if self.total_bases is not None else self.segments * p['bases_per_segment'])
        for name in ('segments', 'total_bases', 'num_reads', 'read_length', 'components', 'repeat_copies', 'branch_spacing_bases'):
            value = getattr(c, name)
            if not isinstance(value, int) or isinstance(value, bool) or value < 1:
                raise ValueError(f'{name} must be a positive integer')
        if c.components > c.segments or not isinstance(c.alternatives, int) or not 2 <= c.alternatives <= 8:
            raise ValueError('Require components <= segments and 2 <= alternatives <= 8')
        if c.total_bases < c.segments or c.branch_spacing_bases < 15:
            raise ValueError('Require at least one base per segment and branch spacing >= 15 bases')
        for name in ('error_fraction', 'error_rate', 'substitution_fraction', 'insertion_fraction', 'branch_probability',
                     'gc', 'short_fraction', 'repeat_fraction', 'tandem_fraction'):
            if not 0 <= getattr(c, name) <= 1:
                raise ValueError(f'{name} must lie in [0, 1]')
        if c.substitution_fraction + c.insertion_fraction > 1 or not math.isfinite(c.length_sigma) or not 0 <= c.length_sigma <= 3:
            raise ValueError('Invalid edit mixture or length sigma (supported range 0..3)')
        return c


def generate_profile(config: ProfileConfig):
    c = config.resolved()
    rng = random.Random(c.seed)
    # All edges advance creation order. Serial, reconvergent bubbles have no
    # cross-links or nesting. A >=15-base connector separates branching events.
    ids = []; edges = []; minima = []; successors = []
    def node(minimum=1):
        v = len(ids); ids.append(f's{v + 1}'); minima.append(minimum); successors.append([]); return v
    def link(a, b):
        edges.append((a, b)); successors[a].append(b)
    for component in range(c.components):
        size = c.segments // c.components + (component < c.segments % c.components)
        previous = node(); remaining = size - 1
        while remaining:
            if remaining >= c.alternatives + 1 and rng.random() < c.branch_probability:
                alts = [node() for _ in range(c.alternatives)]
                connector = node(c.branch_spacing_bases)
                for v in alts: link(previous, v); link(v, connector)
                previous = connector; remaining -= c.alternatives + 1
            else:
                v = node(); link(previous, v); previous = v; remaining -= 1
    required = sum(minima)
    if c.total_bases < required:
        raise ValueError(f'Nucleotide budget {c.total_bases} cannot support branch spacing; minimum {required} for this topology')
    weights = [0. if minima[i] == 1 and rng.random() < c.short_fraction else rng.lognormvariate(0, c.length_sigma)
               for i in range(c.segments)]
    if not any(weights): weights[rng.randrange(c.segments)] = 1.
    extra = c.total_bases - required; total = sum(weights)
    quotas = [extra * w / total for w in weights]; lengths = [m + int(q) for m,q in zip(minima,quotas)]
    for i in sorted(range(c.segments), key=lambda i: (-(quotas[i] % 1), i))[:c.total_bases - sum(lengths)]: lengths[i] += 1
    def dna(n):
        return ''.join(rng.choices('ACGT', weights=((1-c.gc)/2,c.gc/2,c.gc/2,(1-c.gc)/2), k=n))
    # Pools contain only a bounded number of short template blocks. C490 caps
    # each deliberately copied template at two uses; coincidental matches remain.
    pools = {}; sequences = []; duplicated_blocks = tandem_blocks = 0
    for length in lengths:
        chunks = []
        for offset in range(0, length, 32):
            n = min(32, length-offset)
            if rng.random() < c.tandem_fraction:
                motif = dna(rng.choice((1,2,3,4,6))); chunks.append((motif * (n//len(motif)+1))[:n]); tandem_blocks += 1
            elif rng.random() < c.repeat_fraction and c.repeat_copies > 1:
                pool = pools.setdefault(n, [])
                if pool:
                    block, uses = pool[-1]; chunks.append(block); duplicated_blocks += 1
                    if uses + 1 >= c.repeat_copies: pool.pop()
                    else: pool[-1] = (block, uses+1)
                else:
                    block = dna(n); pool.append((block,1)); chunks.append(block)
            else: chunks.append(dna(n))
        sequences.append(''.join(chunks))
    # Longest remaining suffix enables sampling without retries or dead ends.
    suffix = [0]*c.segments
    for v in reversed(range(c.segments)):
        suffix[v] = lengths[v] + max((suffix[w] for w in successors[v]), default=0)
    eligible = [max(0, min(lengths[v], suffix[v]-c.read_length+1)) for v in range(c.segments)]
    cumulative=[]; running=0
    for n in eligible: running+=n; cumulative.append(running)
    if not running:
        raise ValueError(f'No path supports {c.read_length} bases; longest path is {max(suffix)}. Increase total_bases or reduce components/branching.')
    truth=[]; reads={'short_match':[], 'short_err':[]}; error_count=round(c.num_reads*c.error_fraction)
    for number in range(c.num_reads):
        draw=rng.randrange(running); v=bisect_right(cumulative,draw); offset=draw-(cumulative[v-1] if v else 0)
        coordinates=[]; source=[]; remaining=c.read_length
        while remaining:
            take=min(lengths[v]-offset,remaining)
            source.extend(sequences[v][offset:offset+take])
            coordinates.extend({'segment':ids[v],'offset':i,'orientation':'+'} for i in range(offset,offset+take))
            remaining-=take
            if remaining: v=rng.choice([w for w in successors[v] if suffix[w]>=remaining]); offset=0
        category='short_err' if number >= c.num_reads-error_count else 'short_match'
        query=[]; ops=[]
        for base in source:
            if category=='short_err' and rng.random()<c.error_rate:
                choice=rng.random()
                if choice<c.substitution_fraction: query.append(rng.choice([b for b in 'ACGT' if b!=base])); ops.append('X')
                elif choice<c.substitution_fraction+c.insertion_fraction:
                    query.extend([rng.choice('ACGT'),base]); ops.extend(['I','M'])
                else: ops.append('D')
            else: query.append(base); ops.append('M')
        if not query: raise ValueError('Error configuration produced an empty query; reduce error_rate')
        rid=str(number+1); sequence=''.join(query); operations=''.join(ops)
        reads[category].append(SequenceRead(rid,sequence))
        edit_operations=[]; query_offset=0
        for op in ops:
            edit={'op':op}
            if op in 'XI': edit['sequence']=sequence[query_offset]
            edit_operations.append(edit)
            if op in 'MXI': query_offset+=1
        truth.append({'read_id':rid,'category':category,'sequence':sequence,'source_sequence':''.join(source),
                      'coordinates':coordinates,'operations':operations,'edit_operations':edit_operations,'edit_count':sum(o!='M' for o in ops),
                      'edit_rate_source':sum(o!='M' for o in ops)/len(source)})
    segments=dict(zip(ids,sequences)); links=[(ids[a],ids[b]) for a,b in edges]
    details={'deliberately_duplicated_blocks':duplicated_blocks,'tandem_blocks':tandem_blocks,
             'longest_source_path_bases':max(suffix),'eligible_start_positions':running}
    return c,segments,links,reads,truth,details


def write_profile_dataset(directory: str | Path, config: ProfileConfig):
    """Write a new directory only, then validate the serialized artifacts."""
    from .profile_validation import validate_profile_dataset
    dest=Path(directory)
    if dest.exists(): raise ValueError('Output directory must not already exist')
    if 'raw' in dest.resolve().parts: raise ValueError('Output must be outside raw dataset directories')
    c,segments,links,reads,truth,details=generate_profile(config)
    dest.mkdir(parents=True,exist_ok=False)
    with (dest/'graph.gfa').open('w') as f:
        f.write('H\tVN:Z:1.0\n')
        for s,seq in segments.items(): f.write(f'S\t{s}\t{seq}\n')
        for a,b in links: f.write(f'L\t{a}\t+\t{b}\t+\t0M\n')
    for category,records in reads.items(): write_fasta(records,dest/f'{category}.fasta')
    (dest/'truth.json').write_text(json.dumps({'schema':'profile_synthetic_truth_v1','reads':truth},indent=2)+'\n')
    manifest={'schema':'profile_synthetic_dataset_v1','configuration':asdict(c),'generation':details,
              'files':{'graph':'graph.gfa','short_match':'short_match.fasta','short_err':'short_err.fasta','truth':'truth.json'},
              'truth_semantics':'Generating path/edit transcript, not a unique or globally optimal alignment. Error rate uses source bases; error-query length may vary.',
              'profile_deviations':['Rescaled segment lengths and nucleotide budgets; not fitted biological replicas.',
                'Serial nonnested bubbles with >=15-base connectors; no reverse links, overlaps, cycles, or ambiguous bases.',
                'GC and repeat-block controls approximate sequence composition, not empirical k-mer frequency distributions.',
                'Uniform eligible nucleotide starts followed by feasible random branches; not uniform haplotype sampling.'],
              'sha256':{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(dest.iterdir())}}
    (dest/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    stats=validate_profile_dataset(dest)
    manifest['statistics']=stats
    (dest/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    return manifest
