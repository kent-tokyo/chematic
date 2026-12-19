import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

rows = json.loads((Path(__file__).resolve().parent / 'cases.json').read_text())['rows']
worker = '''import chematic,hashlib,json,sys
p=chematic.PipelineV2Config.safe(force_field="mmff94_with_uff_fallback",stereo_policy="verify_only",ring_torsion_policy="diagnostic_only",max_attempts=1,force_field_max_iterations=200)
c=chematic.EnsembleV2Config(p,count=10,base_seed=42,rmsd_threshold=0.5)
r=chematic.conformer_ensemble_smiles_batch_v2([sys.argv[1]],c,threads=1)[0]
canonical=json.dumps(r,sort_keys=True,separators=(',',':'),allow_nan=False).encode()
print(json.dumps({'ok':'result' in r,'kept':len(r.get('result',{}).get('conformers',[])),'error':r.get('error'),'sha256':hashlib.sha256(canonical).hexdigest()}))'''
for row in rows:
    try:
        p = subprocess.run([sys.executable, '-c', worker, row['canonical_smiles']], text=True,
                           capture_output=True, timeout=60, check=True,
                           env=dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1'))
        print(json.dumps({'id': row['nci_id'], **json.loads(p.stdout)}), flush=True)
    except (subprocess.TimeoutExpired, subprocess.CalledProcessError) as exc:
        print(json.dumps({'id': row['nci_id'], 'probe_error': str(exc)}), flush=True)
