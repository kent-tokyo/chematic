import chematic,json,resource,time
positions=[0,10000,50000,100000,250000,400000,550000,700000,850000,999999]
with open('/private/tmp/chembl36-first-million.smi') as f:rows=[x.strip() for x in f]
assert len(rows)==1000000
queries=[rows[i] for i in positions]
t=time.perf_counter();x=chematic.PreparedFingerprintIndex.from_smiles(rows,fp='rdkit_ecfp4');build=time.perf_counter()-t
failed=x.failed_indices();assert len(x)==1000000 and not failed
records=[]
for q in queries:
 t=time.perf_counter_ns(); r=x.search_threshold(q,0.7,k=1000000); elapsed=time.perf_counter_ns()-t
 records.append({'time_ns':elapsed,'hits':sorted((i+1,float(v)) for i,v in r)})
open('/private/tmp/similarity-million-chematic.json','w').write(json.dumps({'build_seconds':build,'rows':len(x),'failed':len(failed),'positions':positions,'rss':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'queries':records}))
print('build',build,'hits',[len(x['hits']) for x in records],flush=True)
