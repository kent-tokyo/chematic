import chematic,hashlib,json,resource,time
positions=[0,10000,50000,100000,250000,400000,550000,700000,850000,999999]
with open('/private/tmp/chembl36-first-million.smi') as f: rows=[x.strip() for x in f]
assert len(rows)==1000000
queries=[rows[i] for i in positions]
t=time.perf_counter();index=chematic.PreparedFingerprintIndex.from_smiles(rows,fp='rdkit_ecfp4');build=time.perf_counter()-t
assert len(index)==1000000 and not index.failed_indices()
records={}
for mode in ('search','threshold0'):
 for k in (1,10,16,17):
  outputs=[];times=[]
  for q in queries:
   t=time.perf_counter_ns()
   result=index.search(q,k=k) if mode=='search' else index.search_threshold(q,0.0,k=k)
   times.append(time.perf_counter_ns()-t);outputs.append(result)
  payload=json.dumps(outputs,separators=(',',':')).encode()
  records[f'{mode}-{k}']={'times_ns':times,'sha256':hashlib.sha256(payload).hexdigest()}
print(json.dumps({'build_seconds':build,'rss':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'records':records}))
