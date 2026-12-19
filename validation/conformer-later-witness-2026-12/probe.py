import json, os, subprocess, sys
from pathlib import Path

rows = json.loads((Path(__file__).parent / 'cases.json').read_text())['rows']
code = '''import hashlib,json,sys,time
import chematic
pipeline = chematic.PipelineV2Config.safe(force_field="mmff94_with_uff_fallback",stereo_policy="verify_only",ring_torsion_policy="diagnostic_only",max_attempts=1,force_field_max_iterations=200)
kw = {} if sys.argv[2]=='default' else {'max_symmetry_mappings':100000,'max_symmetry_visits':10000000}
config = chematic.EnsembleV2Config(pipeline,count=10,base_seed=42,rmsd_threshold=0.5,**kw)
start=time.monotonic()
r=chematic.conformer_ensemble_smiles_batch_v2([sys.argv[1]],config,threads=1)[0]
encoded=json.dumps(r,sort_keys=True,separators=(',',':'),allow_nan=False).encode()
print(json.dumps({'ok':'result' in r,'kept':len(r.get('result',{}).get('conformers',[])),'error':r.get('error'),'result_sha256':hashlib.sha256(encoded).hexdigest(),'seconds':time.monotonic()-start}))'''
for row in rows:
    if row['nci_id'] not in {'11', '112'}:
        continue
    for budget in ('default', 'raised'):
        try:
            p = subprocess.run([sys.executable, '-c', code, row['canonical_smiles'], budget],
                env=dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1'),
                text=True, capture_output=True, timeout=100, check=True)
            print(json.dumps({'id': row['nci_id'], 'budget': budget, **json.loads(p.stdout)}), flush=True)
        except subprocess.TimeoutExpired:
            print(json.dumps({'id': row['nci_id'], 'budget': budget, 'error':'timeout 100s'}), flush=True)
        except subprocess.CalledProcessError as exc:
            print(json.dumps({'id': row['nci_id'], 'budget': budget, 'error':exc.stderr[-500:]}), flush=True)
