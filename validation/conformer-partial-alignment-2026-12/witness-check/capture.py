import json
import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
cases = json.loads((HERE.parent / 'cases.json').read_text())['rows']
worker = '''import chematic,json,sys
m=chematic.from_smiles(sys.argv[1]).add_hydrogens()
p=chematic.PipelineV2Config.safe(force_field="mmff94_with_uff_fallback",stereo_policy="verify_only",ring_torsion_policy="diagnostic_only",max_attempts=1,force_field_max_iterations=200)
def run(r): return m.conformer_ensemble_v2(chematic.EnsembleV2Config(p,count=10,base_seed=42,rmsd_threshold=r))
print(json.dumps({'unpruned':run(0.0),'pruned':run(0.5)},allow_nan=False))'''
out = []
for case in cases:
    if case['nci_id'] not in {'11', '27', '112'}: continue
    process = subprocess.run([sys.executable, '-c', worker, case['canonical_smiles']],
        env=dict(os.environ, CHEMATIC_TRACE_WITNESS='1', OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1'),
        text=True, capture_output=True, timeout=90, check=True)
    traces = [json.loads(line.removeprefix('WITNESS ')) for line in process.stderr.splitlines() if line.startswith('WITNESS ')]
    out.append({'id':case['nci_id'],'smiles':case['canonical_smiles'],
                'result':json.loads(process.stdout),'traces':traces})
    print(case['nci_id'], len(traces), flush=True)
Path(sys.argv[1]).write_text(json.dumps(out, allow_nan=False))
