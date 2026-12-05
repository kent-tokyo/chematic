import itertools,json,math,hashlib,platform,sys
from pathlib import Path
import chematic
fixture=Path('/private/tmp/checked-mmff-false-convergence-fixture.json');data=json.loads(fixture.read_text());mol=chematic.from_smiles(data['smiles']).add_hydrogens();coords=data['coords'];out=[]
for p in itertools.permutations(range(3)):
 inversions=sum(p[i]>p[j] for i in range(3) for j in range(i+1,3)); parity=(-1)**inversions
 for signs in itertools.product((-1,1),repeat=3):
  if parity*math.prod(signs)!=1:continue
  moved=[[signs[i]*v[p[i]]+t for i,t in enumerate((11.0,-7.0,4.0))] for v in coords]
  entry={'permutation':p,'signs':signs}
  for name,retry in [('before',0),('after',500)]:
   try:
    report=mol.optimize_embedded_mmff_checked_report([moved],max_mmff_iters=500,repair_mmff_iters=retry)
    assert len(report['conformers'])==1
    c=report['conformers'][0];f=mol.mmff_force_field(c['coordinates']);e=f.energy();g=max(abs(v) for xyz in f.gradient() for v in xyz)
    assert math.isclose(c['energy'],e,rel_tol=0.0,abs_tol=1e-9)
    entry[name]={'status':c['status'],'outcome':c['outcome'],'energy':e,'max_gradient':g,'coordinates':c['coordinates']}
   except Exception as error:entry[name]={'error':f'{type(error).__name__}: {error}'}
  out.append(entry)
assert len(out)==24
res={'python':sys.version,'platform':platform.platform(),'fixture_sha256':hashlib.sha256(fixture.read_bytes()).hexdigest(),'rows':out}
Path('/private/tmp/chematic-aromatic-rotation-results.json').write_text(json.dumps(res,indent=1,allow_nan=False)+'\n')
for name in ('before','after'):
 print(name,'statuses',{s:sum(r[name].get('status')==s for r in out) for s in (0,1,-1)},'errors',sum('error' in r[name] for r in out))
print('energy improved',sum(r.get('after',{}).get('energy',float('inf'))<r.get('before',{}).get('energy',float('-inf')) for r in out))
print('after energy range',min(r['after']['energy'] for r in out if 'energy' in r['after']),max(r['after']['energy'] for r in out if 'energy' in r['after']))
