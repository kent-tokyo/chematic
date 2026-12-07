import json,tables,numpy as np
from rdkit import Chem,RDLogger
from FPSim2.io.chem import build_fp
RDLogger.DisableLog('rdApp.*');queries=json.load(open('/private/tmp/pubchem-common10m-queries.json'))
with tables.open_file('/private/tmp/pubchem-common10m-fpsim2.h5','r') as f:
 t=f.root.fps;ids=t.col('fp_id');assert len(ids)==10000000
 assert int(ids.min())==1 and int(ids.max())==10000000
 counts=np.bincount(ids.astype(np.int64),minlength=10000001);assert counts[0]==0 and np.all(counts[1:]==1)
 p=t.col('popcnt');assert np.all(p[1:]>=p[:-1]);starts=np.r_[0,np.flatnonzero(p[1:]!=p[:-1])+1];ends=np.r_[starts[1:],len(p)]
 expected=[(int(p[s]),(int(s),int(e))) for s,e in zip(starts,ends)];actual=[(int(c),(int(a),int(b))) for c,(a,b) in f.root.config[4]];assert expected==actual
 for q in queries:
  target=q['position']+1;matches=np.flatnonzero(ids==target);assert len(matches)==1;row=t[int(matches[0])]
  actual_fp=tuple(int(row[name]) for name in t.colnames);m=Chem.MolFromSmiles(q['smiles']);want=tuple(int(v) for v in build_fp(m,'Morgan',{'radius':2,'fpSize':2048},target));assert actual_fp==want,(q['cid'],target)
result={'rows':len(ids),'ids':'exactly 1 through 10000000, once each','popcount':'monotonic; all stored bins verified','query_fingerprints_verified':len(queries)};open('/private/tmp/pubchem-fpsim2-10m-verification.json','w').write(json.dumps(result,indent=2));print(json.dumps(result),flush=True)
