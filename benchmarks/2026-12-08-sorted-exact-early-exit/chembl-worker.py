import chematic,hashlib,json,resource,sys,time
sorted_mode=sys.argv[1]=='sorted';positions=[0,10000,50000,100000,250000,400000,550000,700000,850000,999999]
with open('/private/tmp/chembl36-first-million.smi') as f:rows=[x.strip() for x in f]
assert len(rows)==1000000
queries=[rows[i] for i in positions];t=time.perf_counter();index=chematic.PreparedFingerprintIndex.from_smiles(rows,fp='rdkit_ecfp4',population_sorted=sorted_mode);build=time.perf_counter()-t
assert len(index)==1000000 and not index.failed_indices()
records={}
for threshold in (0.0,0.7,0.9,0.99,1.0):
 for k in (10,1000000):
  if threshold==0.0 and k==1000000:continue
  times=[];outputs=[]
  for query in queries:
   t=time.perf_counter_ns();r=index.search_threshold(query,threshold,k=k);times.append(time.perf_counter_ns()-t);outputs.append(r)
  records[f'{threshold}-{k}']={'times_ns':times,'sha256':hashlib.sha256(json.dumps(outputs,separators=(',',':')).encode()).hexdigest(),'counts':[len(x) for x in outputs]}
print(json.dumps({'mode':sys.argv[1],'build_seconds':build,'rss':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'records':records}))
