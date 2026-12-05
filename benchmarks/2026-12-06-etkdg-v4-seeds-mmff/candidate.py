"""Generate fixed explicit-seed v4/MMFF results from a source Python build."""
import hashlib
import json
import os
import platform
import random
import sys
from pathlib import Path
import chematic
import chematic.chematic as extension

root = Path(__file__).resolve().parents[2]
manifest = root / 'benchmarks/2026-12-06-etkdg-v4-python-wasm/druglike-492.json'
prior_indices = {44, 141, 260, 277, 385, 135, 151, 355, 472, 416, 440, 462, 98}
cases = [c for c in json.loads(manifest.read_text())['cases'] if c['index'] not in prior_indices]
selected = random.Random(211).sample(cases, 16)
rows = []
for c in selected:
    row = {'index': c['index'], 'smiles': c['smiles']}
    try:
        mol = chematic.from_smiles(c['smiles']).add_hydrogens()
        row['atom_table'] = mol.atom_table
        row['bond_table'] = mol.bond_table
        row['molblock'] = mol.to_mol_v3000([])
        row['report'] = mol.etkdg_v4_aio_embed_seeds_mmff_checked([42, 43, 44, 45], max_iterations=5, max_mmff_iters=500)
    except Exception as exc:
        row['error'] = f'{type(exc).__name__}: {exc}'
    rows.append(row)
    print(f'{len(rows)}/{len(selected)}', flush=True)
result = {'platform': platform.platform(), 'python': sys.version,
          'rayon_num_threads': os.environ.get('RAYON_NUM_THREADS'),
          'extension_sha256': hashlib.sha256(Path(extension.__file__).read_bytes()).hexdigest(),
          'manifest_sha256': hashlib.sha256(manifest.read_bytes()).hexdigest(),
          'script_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
          'sample_seed': 211, 'excluded_prior_indices': sorted(prior_indices),
          'seeds': [42, 43, 44, 45], 'max_embedding_attempts': 5, 'max_mmff_iterations': 500,
          'rows': rows}
Path(sys.argv[1]).write_text(json.dumps(result, indent=2, allow_nan=False) + '\n')
