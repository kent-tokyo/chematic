import json,os,subprocess,sys
arms={'chematic':('/private/tmp/frontier-v131','/private/tmp/similarity-million-chematic.py','/private/tmp/similarity-million-chematic.json'),'fpsim2':('/private/tmp/frontier-fpsim2:/private/tmp/frontier-rdkit-2026','/private/tmp/similarity-million-fpsim2.py','/private/tmp/similarity-million-fpsim2.json')}
results=[]
for block in range(6):
 for arm in (['chematic','fpsim2'] if block%2==0 else ['fpsim2','chematic']):
  path,worker,out=arms[arm];env=os.environ.copy();env['PYTHONPATH']=path
  p=subprocess.run([sys.executable,worker],env=env,text=True,capture_output=True,check=True)
  data=json.load(open(out));results.append({'block':block,'arm':arm,'data':data})
  json.dump(results,open('/private/tmp/fpsim2-6-pairs.json','w'),indent=2)
  print(block,arm,p.stdout.strip(),flush=True)
