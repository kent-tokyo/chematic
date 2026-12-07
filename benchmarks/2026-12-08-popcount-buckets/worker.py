import chematic,hashlib,json,resource,time
positions=[0,10000,50000,100000,250000,400000,550000,700000,850000,999999]
with open('/private/tmp/chembl36-first-million.smi') as f:rows=[x.strip() for x in f]
if len(rows)!=1000000: raise ValueError('corpus length')
queries=[rows[i] for i in positions]
t=time.perf_counter();x=chematic.PreparedFingerprintIndex.from_smiles(rows,fp='rdkit_ecfp4');build=time.perf_counter()-t
failed=x.failed_indices()
if len(x)!=1000000 or failed:raise ValueError('index incomplete')
records={}
for threshold in (0.0,0.5,0.7,0.9,0.95,0.99,1.0):
 for k in (10,1000000):
  if threshold==0.0 and k==1000000:continue
  outputs=[];times=[]
  for q in queries:
   t=time.perf_counter_ns();r=x.search_threshold(q,threshold,k=k);times.append(time.perf_counter_ns()-t)
   outputs.append(r)
  payload=json.dumps(outputs,separators=(',',':')).encode()
  records[f'{threshold}-{k}']={'times_ns':times,'counts':[len(v) for v in outputs],'sha256':hashlib.sha256(payload).hexdigest()}
print(json.dumps({'build_seconds':build,'rss':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'records':records}))
