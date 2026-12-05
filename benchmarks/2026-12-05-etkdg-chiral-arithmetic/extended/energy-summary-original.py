import json,hashlib,statistics
from collections import Counter
for sample in ['original','followup']:
 paths=[f'/private/tmp/chematic-chiral-energy-{sample}-{arm}.json' for arm in ['base','fma']]
 a,b=[json.load(open(p)) for p in paths]
 assert a['source_sha256']==b['source_sha256'] and len(a['results'])==len(b['results'])
 print(sample,'statuses',[dict(Counter(x['status'] for x in q['results'])) for q in (a,b)])
 diffs=[]; rd=[]
 for x,y in zip(a['results'],b['results']):
  assert (x['index'],x['smiles'],x['status'])==(y['index'],y['smiles'],y['status'])
  if x['status']!='ok':continue
  diffs.append(y['energy']-x['energy']);rd.append(x['energy']-x['rdkit_energy'])
 print('fma-minus-baseline n',len(diffs),'lower>0.01',sum(d<-.01 for d in diffs),'higher>0.01',sum(d>.01 for d in diffs),'within',sum(abs(d)<=.01 for d in diffs),'median',statistics.median(diffs),'min/max',min(diffs),max(diffs))
 print('baseline-minus-rdkit lower>0.01',sum(d<-.01 for d in rd),'higher>0.01',sum(d>.01 for d in rd),'within',sum(abs(d)<=.01 for d in rd),'median',statistics.median(rd))
 print('output_sha256',[hashlib.sha256(open(p,'rb').read()).hexdigest() for p in paths])
