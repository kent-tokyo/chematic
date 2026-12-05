"""Check recorded exploratory arithmetic and wheel comparisons."""
import gzip
import hashlib
import json
from pathlib import Path

root = Path(__file__).resolve().parent

def load(name):
    with gzip.open(root / (name + '.json.gz'), 'rt') as f:
        return json.load(f)

def maxdiff(a, b):
    assert len(a) == len(b)
    return max(abs(x-y) for x,y in zip(a,b))

wheel = load('../2026-12-06-etkdg-stereo-trajectory/wheel-iterations')
for name in ('etkdg-fullfield-fma-candidate', 'etkdg-fullfield-fma-bfgs'):
    trial = load(name)
    assert len(trial) == len(wheel) == 10
    for a,b in zip(trial,wheel):
        assert (a['index'],a['iterations'],a['status']) == (b['index'],b['iterations'],b['status'])
        assert a['energy'] == b['energy'] and a['gradient'] == b['gradient']
        d=maxdiff(a['coords'],b['coords'])
        if name.endswith('bfgs') and a['iterations']<=100:
            assert d==0
        if name.endswith('bfgs') and a['iterations']==400:
            assert d<1.5e-12
        if a['iterations']==400:
            print(name,a['index'],'400-step max delta',d)

for setname,refname,base,candidate in (
    ('original','etkdg-first-rdkit-original','etkdg-macro4-first-baseline','etkdg-macro4-first-fma'),
    ('followup','etkdg-first-rdkit-followup','etkdg-macro4-followup-baseline','etkdg-macro4-followup-fma'),
):
    ref=load(refname)['rows'];b=load(base)['rows'];c=load(candidate)['rows']
    with gzip.open(root / f'etkdg-macro4-{setname}-sample.json.gz', 'rb') as f:
        sample_hash = hashlib.sha256(f.read()).hexdigest()
    assert load(base)['sample_sha256'] == load(candidate)['sample_sha256'] == sample_hash
    assert [(r['index'],r['smiles']) for r in ref]==[(r['index'],r['smiles']) for r in b]==[(r['index'],r['smiles']) for r in c]
    agree_b=sum(x['status']==y['status'] for x,y in zip(b,ref))
    agree_c=sum(x['status']==y['status'] for x,y in zip(c,ref))
    changes=[x['index'] for x,y in zip(b,c) if x['status']!=y['status']]
    assert (agree_b,agree_c,changes)==({'original':(492,492,[]),'followup':(492,494,[8,339])}[setname])
    print(setname,'first-attempt agreement',agree_b,'->',agree_c,'/',len(ref),'changed',changes)

b=load('etkdg-macro4-quality-baseline');c=load('etkdg-macro4-quality-fma')
assert b['excluded']==c['excluded'] and len(b['excluded'])==8
b=b['cases'];c=c['cases']
assert len(b)==len(c)==492
assert [(r['index'],r['smiles']) for r in b]==[(r['index'],r['smiles']) for r in c]
assert all(r['status']=='ok' and r['chematic_stereo']['matched']==r['chematic_stereo']['specified'] and not r['symmetry_mappings_truncated'] for r in b+c)
assert sum(r['chematic_stereo']['specified'] for r in b) == 198
assert sum(r['chematic_stereo']['specified'] for r in c) == 198
for key,threshold,expected in (
    ('max_unaligned_delta_A',.01,(206,209,12,9)),
    ('rmsd_heavy_symmetry_A',.01,(331,327,12,16)),
    ('rmsd_heavy_symmetry_A',.1,(454,453,11,12)),
):
    x=[r[key]<threshold for r in b];y=[r[key]<threshold for r in c]
    counts=(sum(x),sum(y),sum(not i and j for i,j in zip(x,y)),sum(i and not j for i,j in zip(x,y)))
    assert counts==expected
    print(key,'threshold',threshold,'base/candidate/gained/lost',counts)

def p95(rows):
    values=sorted(r['rmsd_heavy_symmetry_A'] for r in rows)
    position=.95*(len(values)-1)
    i=int(position)
    return values[i] + (position-i)*(values[i+1]-values[i])
assert abs(p95(b)-0.24712451348123796)<1e-12
assert abs(p95(c)-0.31930919041956163)<1e-12
print('symmetry RMSD p95',p95(b),'->',p95(c))
