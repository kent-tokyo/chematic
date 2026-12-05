"""Verify the saved 492 cases against the fixed 500-row seeded sample."""
import hashlib
import json
import random
from pathlib import Path
root=Path(__file__).resolve().parents[2]
manifest=json.loads((Path(__file__).parent/'druglike-492.json').read_text())
corpus=(root/'validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi').read_bytes()
assert hashlib.sha256(corpus).hexdigest()==manifest['corpus_sha256']
lines=[line.split()[0] for line in corpus.decode().splitlines() if line.strip()]
sample=random.Random(manifest['sample_seed']).sample(lines,manifest['sample_size'])
indices={case['index'] for case in manifest['cases']}
excluded={case['index'] for case in manifest['excluded']}
assert len(indices)==492 and len(excluded)==8 and indices.isdisjoint(excluded)
assert indices|excluded==set(range(500))
assert all(sample[case['index']]==case['smiles'] for case in manifest['cases'])
print('492 saved cases match the fixed corpus and seeded sample; saved v3 exclusions are not re-evaluated')
