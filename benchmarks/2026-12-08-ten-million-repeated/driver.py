import json,os,subprocess,sys
sites={'base':'/private/tmp/frontier-source-base-site','candidate':'/private/tmp/frontier-popcount2-site'};results=[]
for block in range(3):
 for arm in (['base','candidate'] if block%2==0 else ['candidate','base']):
  env=os.environ.copy();env['PYTHONPATH']=sites[arm];env['RAYON_NUM_THREADS']='1'
  p=subprocess.run([sys.executable,'/private/tmp/ten-million-duplicates-worker.py'],env=env,text=True,capture_output=True,check=True)
  results.append({'block':block,'arm':arm,'data':json.loads(p.stdout)})
  with open('/private/tmp/ten-million-duplicates-results.json','w') as f:json.dump(results,f,indent=2)
  print('finished',block,arm,flush=True)
