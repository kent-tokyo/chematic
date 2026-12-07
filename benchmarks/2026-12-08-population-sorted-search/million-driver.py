import json,os,subprocess,sys
results=[]
for block in range(6):
 for mode in (['original','sorted'] if block%2==0 else ['sorted','original']):
  env=os.environ.copy();env['PYTHONPATH']='/private/tmp/frontier-sorted-site';env['RAYON_NUM_THREADS']='1'
  p=subprocess.run([sys.executable,'/private/tmp/population-sorted-million-worker.py',mode],env=env,text=True,capture_output=True,check=True)
  results.append({'block':block,'mode':mode,'data':json.loads(p.stdout)})
  with open('/private/tmp/population-sorted-million-results.json','w') as f:json.dump(results,f,indent=2)
  print('finished',block,mode,flush=True)
