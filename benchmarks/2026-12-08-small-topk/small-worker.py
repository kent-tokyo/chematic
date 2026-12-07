import chematic,hashlib,json,time
with open('/private/tmp/chembl36-first-million.smi') as f:rows=[next(f).strip() for _ in range(10000)]
records={}
for n in (4095,4096,10000):
 index=chematic.PreparedFingerprintIndex.from_smiles(rows[:n],fp='rdkit_ecfp4');assert not index.failed_indices()
 for k in (1,10,16,17):
  times=[];outputs=[]
  for j in range(100):
   query=rows[(j*37)%n];t=time.perf_counter_ns();res=index.search(query,k=k);times.append(time.perf_counter_ns()-t);outputs.append(res)
  records[f'{n}-{k}']={'times_ns':times,'sha256':hashlib.sha256(json.dumps(outputs,separators=(',',':')).encode()).hexdigest()}
print(json.dumps(records))
