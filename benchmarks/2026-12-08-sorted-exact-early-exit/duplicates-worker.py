import chematic,hashlib,json,resource,sys,time
with open('/private/tmp/chembl36-first-million.smi') as f:
 rows=[line.strip() for line in f]
seeds=[rows[i] for i in [0,10000,50000,100000,250000,400000,550000,700000,850000,999999]]
rows=seeds*100000
t=time.perf_counter();idx=chematic.PreparedFingerprintIndex.from_smiles(rows,fp='rdkit_ecfp4',population_sorted=True);setup=time.perf_counter()-t
assert len(idx)==1000000 and not idx.failed_indices()
records={}
for k in (10,1000,1000000):
 times=[];outputs=[]
 for query in seeds:
  start=time.perf_counter_ns();result=idx.search_threshold(query,1.0,k=k);times.append(time.perf_counter_ns()-start)
  outputs.append({'count':len(result),'digest':hashlib.sha256(json.dumps(result,separators=(',',':')).encode()).hexdigest()})
 records[str(k)]={'times_ns':times,'outputs':outputs}
print(json.dumps({'build_seconds':setup,'rss':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'records':records}))
