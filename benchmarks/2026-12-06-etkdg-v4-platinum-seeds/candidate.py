"""Run explicit-seed v4 checked MMFF on the exposed Platinum development set."""
import argparse
import gzip
import hashlib
import json
import os
import platform
import sys
from pathlib import Path
import chematic
import chematic.chematic as extension

ROOT = Path(__file__).resolve().parents[2]
BASELINE = ROOT / 'benchmarks/2026-12-05-checked-corrected-embedding/results.json.gz'
BASELINE_SHA = 'fbae23998df5b448f928a9847296e0d57787b5dc5b19e7055d9ca914747c2470'
def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--limit', type=int, default=0, help='smoke test limit; 0 means all 402')
    args = p.parse_args()
    if sha(BASELINE) != BASELINE_SHA: p.error('baseline hash mismatch')
    with gzip.open(BASELINE, 'rt') as stream: baseline = json.load(stream)
    selected = [r for r in baseline['rows'] if r.get('checked', {}).get('status') == 'ok']
    if len(selected) != 402: p.error('baseline selection is not 402 records')
    if args.limit < 0: p.error('limit must be nonnegative')
    if args.limit: selected = selected[:args.limit]
    metadata = {'kind': 'metadata', 'baseline_sha256': sha(BASELINE), 'script_sha256': sha(__file__),
                'extension_sha256': sha(extension.__file__), 'platform': platform.platform(), 'python': sys.version,
                'rayon_num_threads': os.environ.get('RAYON_NUM_THREADS'), 'limit': args.limit,
                'selected': len(selected), 'seeds': [42,43,44,45], 'max_embedding_attempts': 5,
                'max_mmff_iterations': 500, 'repair_iterations': 0}
    with args.output.open('w') as out:
        out.write(json.dumps(metadata, allow_nan=False) + '\n'); out.flush()
        for number, case in enumerate(selected, 1):
            row = {'kind': 'row', 'index': case['index'], 'name': case['name'], 'smiles': case['smiles']}
            try:
                mol = chematic.from_smiles(case['smiles']).add_hydrogens()
                row['atom_table'], row['bond_table'] = mol.atom_table, mol.bond_table
                row['molblock'] = mol.to_mol_v3000([])
                row['report'] = mol.etkdg_v4_aio_embed_seeds_mmff_checked([42,43,44,45], max_iterations=5, max_mmff_iters=500)
            except Exception as error:
                row['error'] = f'{type(error).__name__}: {error}'
            out.write(json.dumps(row, allow_nan=False, separators=(',', ':')) + '\n'); out.flush()
            print(f'{number}/{len(selected)} index={case["index"]}', flush=True)

if __name__ == '__main__': main()
