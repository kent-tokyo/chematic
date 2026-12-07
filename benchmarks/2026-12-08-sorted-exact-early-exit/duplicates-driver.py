import json,os,subprocess,sys
results=[]
for block in range(4):
 for arm in (['base','candidate'] if block%2==0 else ['candidate','base']):
  env=os.environ.copy();env['PYTHONPATH']={'base':'/private/tmp/frontier-min-intersection-site','candidate':'/private/tmp/frontier-early-exact-site'}[arm];env['RAYON_NUM_THREADS']='1'
  proc=subprocess.run([sys.executable,'/private/tmp/early-exact-duplicates-worker.py'],env=env,text=True,capture_output=True,check=True)
  results.append({'block':block,'arm':arm,'data':json.loads(proc.stdout)})
  with open('/private/tmp/early-exact-duplicates-results.json','w') as f:json.dump(results,f,indent=2)
  print('finished',block,arm,flush=True)
