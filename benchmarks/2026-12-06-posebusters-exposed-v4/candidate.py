"""Run fixed-budget chematic v4 seeds on overlap-excluded development inputs."""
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


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--prepared', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--limit', type=int, default=0, help='smoke test only; 0 is all cases')
    args = parser.parse_args()
    lines = [json.loads(line) for line in args.prepared.read_text().splitlines()]
    selection = Path(__file__).resolve().parents[2] / 'benchmarks/2026-12-06-posebusters-partial-audit/results.json.gz'
    if (len(lines) != 139 or lines[0]['selected'] != 138 or args.limit < 0
            or lines[0]['script_sha256'] != sha(Path(__file__).with_name('prepare.py'))
            or lines[0]['selection_sha256'] != sha(selection)):
        parser.error('invalid preparation metadata or limit')
    prior = json.loads(gzip.decompress(selection.read_bytes()))
    selected = sorted(r['member_sha256'] for r in prior['candidates'] if r['status'] == 'excluded_overlap')
    if len(selected) != 138 or [r['member_sha256'] for r in lines[1:]] != selected:
        parser.error('prepared rows differ from overlap-excluded selection')
    metadata = {'kind': 'metadata', 'prepared_sha256': sha(args.prepared),
                'script_sha256': sha(Path(__file__)), 'extension_sha256': sha(extension.__file__),
                'python': sys.version, 'platform': platform.platform(), 'rayon_num_threads': os.environ.get('RAYON_NUM_THREADS'),
                'seeds': [42, 43, 44, 45], 'max_embedding_attempts': 5, 'max_mmff_iterations': 500,
                'repair_iterations': 0, 'limit': args.limit, 'purpose': 'exposed development only'}
    rows = lines[1:args.limit+1] if args.limit else lines[1:]
    metadata['selected'] = len(rows)
    with args.output.open('w') as out:
        out.write(json.dumps(metadata, allow_nan=False) + '\n')
        out.flush()
        for number, case in enumerate(rows, 1):
            row = {'kind': 'row', 'member_sha256': case['member_sha256']}
            if 'error' in case:
                row['error'] = 'preparation: ' + case['error']
            else:
                row['smiles'] = case['smiles']
                try:
                    mol = chematic.from_smiles(case['smiles']).add_hydrogens()
                    row['atom_table'], row['bond_table'] = mol.atom_table, mol.bond_table
                    row['molblock'] = mol.to_mol_v3000([])
                    row['report'] = mol.etkdg_v4_aio_embed_seeds_mmff_checked(
                        [42, 43, 44, 45], max_iterations=5, max_mmff_iters=500)
                except Exception as error:
                    row['error'] = type(error).__name__ + ': ' + str(error)
            out.write(json.dumps(row, allow_nan=False, separators=(',', ':')) + '\n')
            out.flush()
            if number % 10 == 0:
                print(number, '/', len(rows), flush=True)


if __name__ == '__main__':
    main()
