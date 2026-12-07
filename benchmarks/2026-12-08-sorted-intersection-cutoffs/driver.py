import json,os,subprocess,sys
results=[]
for block in range(6):
 for arm in (['base','candidate'] if block%2==0 else ['candidate','base']):
  env=os.environ.copy();env['PYTHONPATH']={'base':'/private/tmp/frontier-sorted-site','candidate':'/private/tmp/frontier-min-intersection-site'}[arm];env['RAYON_NUM_THREADS']='1'
  p=subprocess.run([sys.executable,'/private/tmp/population-sorted-million-worker.py','sorted'],env=env,text=True,capture_output=True,check=True)
  results.append({'block':block,'arm':arm,'data':json.loads(p.stdout)})
  with open('/private/tmp/min-intersection-million-results.json','w') as f:json.dump(results,f,indent=2)
  print('finished',block,arm,flush=True)
