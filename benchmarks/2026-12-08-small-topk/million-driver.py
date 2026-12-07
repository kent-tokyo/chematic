import json,os,subprocess,sys
sites={'base':'/private/tmp/frontier-threshold3-site','candidate':'/private/tmp/frontier-topk-site'}
results=[]
for block in range(6):
 for arm in (['base','candidate'] if block%2==0 else ['candidate','base']):
  env=os.environ.copy();env['PYTHONPATH']=sites[arm]
  p=subprocess.run([sys.executable,'/private/tmp/similarity-topk-worker.py'],env=env,text=True,capture_output=True,check=True)
  results.append({'block':block,'arm':arm,'data':json.loads(p.stdout)})
  with open('/private/tmp/similarity-topk-pairs.json','w') as f:json.dump(results,f,indent=2)
  print('finished',block,arm,flush=True)
