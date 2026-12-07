import json, os, subprocess, sys, time
sites={'base':'/private/tmp/frontier-source-base-site','candidate':'/private/tmp/frontier-threshold3-site'}
results=[]
for block in range(6):
 for arm in (['base','candidate'] if block%2==0 else ['candidate','base']):
  env=os.environ.copy();env['PYTHONPATH']=sites[arm]
  p=subprocess.run([sys.executable,'/private/tmp/similarity-threshold-worker.py'],env=env,text=True,capture_output=True,check=True)
  data=json.loads(p.stdout);results.append({'block':block,'arm':arm,'data':data})
  with open('/private/tmp/similarity-threshold3-pairs.json','w') as f:json.dump(results,f,indent=2)
  print('finished',block,arm,flush=True)
