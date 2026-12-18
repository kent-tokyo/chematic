import json,os,subprocess,sys,time
from pathlib import Path
rows=json.loads((Path(__file__).parent / 'cases.json').read_text())['rows']
ids={'11','17','27','62','68','85','90','103','108','110','112','134','136'}
code='''import chematic,json,sys,time,resource
p=chematic.PipelineV2Config.safe(force_field="mmff94_with_uff_fallback",stereo_policy="verify_only",ring_torsion_policy="diagnostic_only",max_attempts=1,force_field_max_iterations=200)
c=chematic.EnsembleV2Config(p,count=10,base_seed=42,rmsd_threshold=0.5)
t=time.monotonic(); r=chematic.conformer_ensemble_smiles_batch_v2([sys.argv[1]],c,threads=1)[0]; print(json.dumps({"ok":"result" in r,"kept":len(r.get("result",{}).get("conformers",[])),"error":r.get("error"),"seconds":time.monotonic()-t,"peak_rss_bytes":resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}))'''
for r in rows:
 if r['nci_id'] not in ids: continue
 try:
  x=subprocess.run([sys.executable,'-c',code,r['canonical_smiles']],capture_output=True,text=True,timeout=40,check=True,env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1'))
  print(json.dumps({'id':r['nci_id'],**json.loads(x.stdout)}),flush=True)
 except subprocess.TimeoutExpired: print(json.dumps({'id':r['nci_id'],'error':'timeout 40s'}),flush=True)
 except subprocess.CalledProcessError as e: print(json.dumps({'id':r['nci_id'],'error':e.stderr[-500:]}),flush=True)
