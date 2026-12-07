import chematic,hashlib,json,resource,time
positions=(0,50000,250000,550000,999999)
with open('/private/tmp/chembl36-first-million.smi') as f: rows=[s.strip() for s in f]
assert len(rows)==1000000
queries=[rows[i] for i in positions]; expanded=rows*10
start=time.perf_counter();index=chematic.PreparedFingerprintIndex.from_smiles(expanded,fp='rdkit_ecfp4');build=time.perf_counter()-start
assert len(index)==10000000 and not index.failed_indices()
records={}
for mode in ('top10','threshold0.7','threshold0.9','threshold0.99','threshold1.0'):
 outputs=[];times=[]
 for q in queries:
  start=time.perf_counter_ns()
  result=index.search(q,k=10) if mode=='top10' else index.search_threshold(q,float(mode[9:]),k=10)
  times.append(time.perf_counter_ns()-start);outputs.append(result)
 payload=json.dumps(outputs,separators=(',',':')).encode()
 records[mode]={'times_ns':times,'counts':[len(v) for v in outputs],'sha256':hashlib.sha256(payload).hexdigest()}
print(json.dumps({'rows':len(index),'unique_source_rows':len(rows),'build_seconds':build,'peak_rss':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'positions':positions,'records':records}))
