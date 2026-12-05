import json,statistics,hashlib
import numpy as np
p1='/private/tmp/chematic-dg-gradient-platinum-base.json';p2='/private/tmp/chematic-dg-gradient-platinum-corrected.json'
a,b=[json.load(open(p)) for p in (p1,p2)]
assert a['archive_sha256']==b['archive_sha256'] and a['split_sha256']==b['split_sha256'] and a['script_sha256']==b['script_sha256'] and len(a['rows'])==len(b['rows'])==404
valid=[]
for x,y in zip(a['rows'],b['rows']):
 assert (x['index'],x['name'])==(y['index'],y['name'])
 if 'input_error' in x or 'input_error' in y:
  assert x.get('input_error')==y.get('input_error');continue
 assert x['rdkit']==y['rdkit'] and x['smiles']==y['smiles'] and x['candidate']['status']==y['candidate']['status']=='ok'
 valid.append((x,y))
print('total',len(a['rows']),'valid',len(valid),'excluded',len(a['rows'])-len(valid))
for tag, select in [('rdkit',lambda x,y:x['rdkit']),('base',lambda x,y:x['candidate']),('corrected',lambda x,y:y['candidate'])]:
 v=[select(x,y) for x,y in valid];r=[x['rmsd_A'] for x in v]
 g=lambda z: any(z['geometry'][k]>0 for k in ('bond_violations','angle_violations','heavy_atom_clashes'))
 print(tag,'<=1A',sum(x<=1 for x in r),'<=2A',sum(x<=2 for x in r),'median/p95/max',*[round(float(q),5) for q in np.percentile(r,[50,95,100])],'geometry flagged',sum(g(x) for x in v),'stereo matched/inverted/unassigned',sum(x['stereo']['matched'] for x in v),sum(len(x['stereo']['inverted']) for x in v),sum(len(x['stereo']['unassigned']) for x in v))
print('paired 1A both/base_only/corrected_only/neither',*[sum(f(x['candidate']['rmsd_A']<=1,y['candidate']['rmsd_A']<=1) for x,y in valid) for f in (lambda a,b:a and b,lambda a,b:a and not b,lambda a,b:b and not a,lambda a,b:not a and not b)])
print('paired >0.01A improvement/degradation',sum(x['candidate']['rmsd_A']-y['candidate']['rmsd_A']>.01 for x,y in valid),sum(y['candidate']['rmsd_A']-x['candidate']['rmsd_A']>.01 for x,y in valid))
for p in (p1,p2,__file__):print(p,hashlib.sha256(open(p,'rb').read()).hexdigest())
