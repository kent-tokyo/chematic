import json, sys, time, hashlib, importlib
from pathlib import Path
import chematic
ids={'mcs-%03d'%x for x in (0,3,5,7,8,11,13,16,19,20,23,27,31,36,38,41,42,43,45,47,48,49,54,56,57,58,60,62,63)}
rows=[json.loads(line) for line in Path('validation/trust_holdouts/v2/mcs-comparison.jsonl').read_text().splitlines()];out=[]
for row in rows:
 if row['id'] not in ids:continue
 entry={'id':row['id']}
 try:
  mols=[chematic.from_smiles(v['smiles']) for v in row['inputs']]
  start=time.perf_counter();q,timed=chematic.find_mcs_smarts_checked(mols,atom_compare=row['atom_compare'],bond_compare=row['bond_compare'],bond_count_first=True,rdkit_view=True,timeout_ms=2000);entry.update(seconds=time.perf_counter()-start,smarts=q,timed_out=timed)
 except Exception as e:entry['error']=f'{type(e).__name__}: {e}'
 out.append(entry)
p=Path(importlib.import_module('chematic.chematic').__file__)
Path(sys.argv[1]).write_text(json.dumps({'extension_sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'rows':out},indent=2)+'\n')
