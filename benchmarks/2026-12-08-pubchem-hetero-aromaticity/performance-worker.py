import gzip,hashlib,json,struct,time
import chematic
paths={'chembl':'/private/tmp/chembl36-first-million.smi','pubchem':'/private/tmp/pubchem-common10m.smi.gz'};result={}
for name,path in paths.items():
 opn=gzip.open if path.endswith('.gz') else open
 with opn(path,'rt') as f:rows=[next(f).strip() for _ in range(100000)]
 for op in ('morgan','tpsa'):
  t=time.perf_counter_ns();out=[]
  for s in rows:
   m=chematic.from_smiles(s);out.append(m.rdkit_ecfp_config(2,2048) if op=='morgan' else m.tpsa)
  elapsed=time.perf_counter_ns()-t
  h=hashlib.sha256()
  for v in out:h.update(v if op=='morgan' else struct.pack('<d',v))
  result[f'{name}-{op}']={'time_ns':elapsed,'sha256':h.hexdigest()}
print(json.dumps(result))
