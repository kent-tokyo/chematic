import os,subprocess,sys,time
processes=[];logs=[];env=os.environ.copy();env['PYTHONPATH']='/private/tmp/frontier-popcount2-site:/private/tmp/frontier-rdkit-2026';env['OMP_NUM_THREADS']='1';env['OPENBLAS_NUM_THREADS']='1'
try:
 for block in range(4):
  f=open(f'/private/tmp/pubchem-chunk-{block}.log','w');logs.append(f)
  processes.append(subprocess.Popen([sys.executable,'/private/tmp/filter-pubchem-chunk.py',str(block)],env=env,stdout=f,stderr=subprocess.STDOUT))
 while True:
  codes=[p.poll() for p in processes]
  for i,c in enumerate(codes):
   if c is not None and c!=0:raise RuntimeError(f'block {i} failed: {c}; see its log')
  if all(c is not None for c in codes):break
  time.sleep(2)
 print('All four chunks completed',flush=True)
finally:
 for p in processes:
  if p.poll() is None:p.terminate()
 for p in processes:p.wait()
 for f in logs:f.close()
