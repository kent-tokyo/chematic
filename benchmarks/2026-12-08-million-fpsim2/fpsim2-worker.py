from FPSim2 import FPSim2Engine
import json,resource,time
positions=[0,10000,50000,100000,250000,400000,550000,700000,850000,999999]
queries={}
with open('/private/tmp/chembl36-first-million.smi') as f:
 for i,s in enumerate(f):
  if i in positions:queries[i]=s.strip()
t=time.perf_counter();x=FPSim2Engine('/private/tmp/fpsim2-million.h5');load=time.perf_counter()-t
assert len(x.fps)==1000000
records=[]
for i in positions:
 t=time.perf_counter_ns(); r=x.similarity(queries[i],0.7,n_workers=1); elapsed=time.perf_counter_ns()-t
 records.append({'time_ns':elapsed,'hits':sorted((int(v['mol_id']),float(v['coeff'])) for v in r)})
open('/private/tmp/similarity-million-fpsim2.json','w').write(json.dumps({'load_seconds':load,'rows':len(x.fps),'positions':positions,'rss':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'queries':records}))
print('load',load,'hits',[len(x['hits']) for x in records],flush=True)
