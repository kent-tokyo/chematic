import sys, hashlib, json, resource, time
from itertools import islice
import chematic
threads=int(sys.argv[1]); size=10000
q=chematic.SmartsSet(json.load(open('/private/tmp/mixed-first-100.json')))
h=hashlib.sha256();elapsed=rows=failures=0
with open('/private/tmp/chembl36-first-million.smi') as f:
 while True:
  batch=[s.strip() for s in islice(f,size)]
  if not batch: break
  t=time.perf_counter_ns(); output=q.get_matches_smiles(batch,n_threads=threads);elapsed+=time.perf_counter_ns()-t
  if len(output)!=len(batch):raise ValueError('output count')
  for matches in output:
   rows+=1
   if matches is None: failures+=1; h.update(b'ERROR\n');continue
   mask=sum(1<<i for i in matches)
   h.update(f'{mask:025x}\n'.encode())
print(json.dumps({'threads':threads,'rows':rows,'failures':failures,'timed_ns':elapsed,'output_sha256':h.hexdigest(),'rss':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}))
