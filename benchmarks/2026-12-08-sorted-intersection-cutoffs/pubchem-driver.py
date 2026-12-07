import argparse,json,os,subprocess,sys
p=argparse.ArgumentParser();p.add_argument('--limit',type=int,default=10000000);p.add_argument('--h5',default='/private/tmp/pubchem-common10m-fpsim2.h5');p.add_argument('--blocks',type=int,default=3);p.add_argument('--output',default='/private/tmp/pubchem-min-intersection-queries.json');a=p.parse_args()
sites={'base':'/private/tmp/frontier-sorted-site','candidate':'/private/tmp/frontier-min-intersection-site','fpsim2':'/private/tmp/frontier-fpsim2:/private/tmp/frontier-rdkit-2026'};arms=list(sites);results=[]
for block in range(a.blocks):
 order=arms[block%3:]+arms[:block%3]
 for arm in order:
  env=os.environ.copy();env['PYTHONPATH']=sites[arm];env['RAYON_NUM_THREADS']='1';env['OMP_NUM_THREADS']='1';env['OPENBLAS_NUM_THREADS']='1'
  p=subprocess.run([sys.executable,'/private/tmp/pubchem-min-intersection-query-worker.py','--arm',arm,'--block',str(block),'--limit',str(a.limit),'--h5',a.h5],env=env,text=True,capture_output=True,check=True)
  results.append(json.loads(p.stdout));json.dump(results,open(a.output,'w'),indent=2)
  print('finished',block,arm,flush=True)
