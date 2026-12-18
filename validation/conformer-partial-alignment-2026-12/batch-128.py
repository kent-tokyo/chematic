import hashlib
import json
import sys
import time
from pathlib import Path

import chematic

raw = Path(sys.argv[1]).read_bytes()
cases = json.loads(raw)['rows']
p = chematic.PipelineV2Config.safe(force_field='mmff94_with_uff_fallback',
    stereo_policy='verify_only', ring_torsion_policy='diagnostic_only',
    max_attempts=1, force_field_max_iterations=200)
c = chematic.EnsembleV2Config(p, count=10, base_seed=42, rmsd_threshold=0.5)
start = time.perf_counter()
outcomes = chematic.conformer_ensemble_smiles_batch_v2(
    [item['canonical_smiles'] for item in cases], c, threads=8)
seconds = time.perf_counter() - start
assert len(outcomes) == len(cases)
rows = []
for case, result in zip(cases, outcomes):
    data = json.dumps(result, sort_keys=True, separators=(',', ':'), allow_nan=False).encode()
    rows.append({'id': case['nci_id'], 'ok': 'result' in result,
        'kept': len(result.get('result', {}).get('conformers', [])),
        'error': result.get('error'), 'sha256': hashlib.sha256(data).hexdigest()})
print(json.dumps({'input_sha256': hashlib.sha256(raw).hexdigest(),
                  'seconds': seconds, 'threads': 8, 'rows': rows}, indent=2))
