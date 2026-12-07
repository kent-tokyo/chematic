import argparse,gzip,json,resource,time
p=argparse.ArgumentParser();p.add_argument('--arm',choices=('base','candidate','fpsim2'),required=True);p.add_argument('--block',type=int,required=True);p.add_argument('--limit',type=int,default=10000000);p.add_argument('--h5',default='/private/tmp/pubchem-common10m-fpsim2.h5');a=p.parse_args()
queries=json.load(open('/private/tmp/pubchem-common10m-queries.json'));shift=(a.block*3)%len(queries);queries=queries[shift:]+queries[:shift]
if a.arm=='fpsim2':
 from FPSim2 import FPSim2Engine
 started=time.perf_counter();index=FPSim2Engine(a.h5);setup=time.perf_counter()-started
 if len(index.fps)!=a.limit:raise RuntimeError('FPSim2 index length')
else:
 import chematic
 with gzip.open('/private/tmp/pubchem-common10m.smi.gz','rt') as f:rows=[next(f).strip() for _ in range(a.limit)]
 started=time.perf_counter();index=chematic.PreparedFingerprintIndex.from_smiles(rows,fp='rdkit_ecfp4',population_sorted=True);setup=time.perf_counter()-started
 if len(index)!=a.limit or index.failed_indices():raise RuntimeError('chematic index incomplete')
records={}
for threshold in (0.7,0.9,0.99,1.0):
 per_query=[]
 for q in queries:
  started=time.perf_counter_ns()
  result=index.similarity(q['smiles'],threshold,n_workers=1) if a.arm=='fpsim2' else index.search_threshold(q['smiles'],threshold,k=a.limit)
  elapsed=time.perf_counter_ns()-started
  if len(result)>100000:raise RuntimeError(f'excessive result size: {len(result)}')
  hits=sorted((int(x['mol_id'])-1,float(x['coeff'])) for x in result) if a.arm=='fpsim2' else sorted((int(i),float(v)) for i,v in result)
  per_query.append({'position':q['position'],'cid':q['cid'],'time_ns':elapsed,'hits':hits})
 records[str(threshold)]=per_query
if a.arm!='fpsim2':
 per_query=[]
 for q in queries:
  started=time.perf_counter_ns();result=index.search(q['smiles'],k=10);elapsed=time.perf_counter_ns()-started
  per_query.append({'position':q['position'],'cid':q['cid'],'time_ns':elapsed,'hits':result})
 records['top10']=per_query
 per_query=[]
 for q in queries:
  started=time.perf_counter_ns();result=index.search_threshold(q['smiles'],1.0,k=10);elapsed=time.perf_counter_ns()-started
  per_query.append({'position':q['position'],'cid':q['cid'],'time_ns':elapsed,'hits':result})
 records['exact10']=per_query
print(json.dumps({'arm':a.arm,'block':a.block,'rows':a.limit,'setup_seconds':setup,'peak_rss':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'records':records},separators=(',',':')))
