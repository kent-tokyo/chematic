import subprocess,sys,os,json
threads=[1,2,4,8,16,32]; blocks=[]; expected='744f3d9c789bdc5583c18e6604b2fb4c4c75ba6862f5405bca2226facb3547f4'
for i in range(5):
 order=threads[i%len(threads):]+threads[:i%len(threads)]; row={}
 for n in order:
  output=subprocess.check_output([sys.executable,'/private/tmp/smarts-scaling-worker.py',str(n)],env={**os.environ,'PYTHONPATH':'/private/tmp/frontier-v131'},text=True)
  v=json.loads(output)
  if v['rows']!=1000000 or v['failures'] or v['output_sha256']!=expected:raise ValueError(f'output mismatch {n}')
  row[str(n)]=v
  print(f'block {i+1} threads {n} {v["timed_ns"]/1e9:.3f}s',flush=True)
 blocks.append({'order':order,'arms':row})
 open('/private/tmp/smarts-scaling-results.json','w').write(json.dumps({'blocks':blocks},indent=2)+'\n')
