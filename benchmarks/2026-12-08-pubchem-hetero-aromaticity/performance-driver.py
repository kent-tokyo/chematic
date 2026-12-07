import json,os,subprocess,sys
sites={'base':'/private/tmp/frontier-source-base-site','candidate':'/private/tmp/frontier-hetero-site'};results=[]
for block in range(5):
 for arm in (['base','candidate'] if block%2==0 else ['candidate','base']):
  env=os.environ.copy();env['PYTHONPATH']=sites[arm];env['OMP_NUM_THREADS']='1';env['OPENBLAS_NUM_THREADS']='1'
  p=subprocess.run([sys.executable,'/private/tmp/bench-hetero-performance.py'],env=env,text=True,capture_output=True,check=True)
  results.append({'block':block,'arm':arm,'data':json.loads(p.stdout)})
  with open('/private/tmp/hetero-performance-pairs.json','w') as f:json.dump(results,f,indent=2)
  print('finished',block,arm,flush=True)
