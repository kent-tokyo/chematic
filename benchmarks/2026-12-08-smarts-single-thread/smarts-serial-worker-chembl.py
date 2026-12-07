import chematic,hashlib,json,resource,time
rows=[line.strip() for _,line in zip(range(1000),open('/private/tmp/chematic-speed-project/scripts/fixtures/chembl_accuracy_corpus_4999.smi'))]
patterns=json.load(open('/private/tmp/mixed-first-100.json'))
s=chematic.SmartsSet(patterns)
mols=[chematic.from_smiles(x) for x in rows]
result={}
for size in (1,10,100,1000):
 for mode in ('smiles','molecules'):
  data=rows if mode=='smiles' else mols
  batches=[data[i:i+size] for i in range(0,len(data),size)]
  start=time.perf_counter_ns(); outputs=[]
  for batch in batches:
   if mode=='smiles': outputs.extend(s.get_matches_smiles(batch,n_threads=1))
   else: outputs.extend(s.get_matches_many(batch,n_threads=1))
  elapsed=time.perf_counter_ns()-start
  result[f'{mode}-{size}']={'ns':elapsed,'sha256':hashlib.sha256(json.dumps(outputs,separators=(',',':')).encode()).hexdigest()}
result['rss']=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
print(json.dumps(result))
