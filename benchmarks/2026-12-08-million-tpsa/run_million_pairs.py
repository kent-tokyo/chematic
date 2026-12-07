import os, subprocess, json, sys
script='scripts/benchmarks/bench_million_tpsa.py'
corpus='/private/tmp/chembl36-first-million.smi'
arms=[('chematic','/private/tmp/frontier-v131'),('rdkit',None),('cosmolkit','/private/tmp/frontier-cosmol')]
expected={name:json.load(open('/private/tmp/million-'+('cosmol' if name=='cosmolkit' else name)+'-1.tsv.json'))['output_sha256'] for name,_ in arms}
blocks=[]
for i in range(5):
 order=arms[i%3:]+arms[:i%3]; row={}
 for name,path in order:
  env=os.environ.copy(); env.pop('PYTHONPATH',None)
  if path: env['PYTHONPATH']=path
  out=f'/private/tmp/million-repeat-{name}.tsv'
  proc=subprocess.run([sys.executable,script,'--engine',name,'--corpus',corpus,'--output',out],env=env,check=True,capture_output=True,text=True)
  record=json.loads(proc.stdout)
  if record['output_sha256']!=expected[name]:raise ValueError(f'{name} output changed')
  row[name]=record
  print(f'block {i+1} {name} {record["timed_ns"]/1e9:.3f}s',flush=True)
 blocks.append({'order':[name for name,_ in order],'arms':row})
 open('/private/tmp/million-pairs.json','w').write(json.dumps({'blocks':blocks},indent=2)+'\n')
