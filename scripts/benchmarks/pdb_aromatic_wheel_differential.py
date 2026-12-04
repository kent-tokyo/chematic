#!/usr/bin/env python3
"""Compare PDB CONECT readback from aromatic SDF with two chematic wheels."""
import argparse
import hashlib
import json
import platform
import random
import subprocess
import sys
import tempfile
from pathlib import Path

CORPUS = Path(__file__).resolve().parents[2] / 'validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi'
ARM = r'''
import json, sys
sys.path.insert(0, sys.argv[1])
import chematic
rows = []
for row in json.load(open(sys.argv[2])):
    try:
        rows.append({'pdb': chematic.convert(row['sdf'], 'sdf', 'pdb')})
    except Exception as exc:
        rows.append({'error': f'{type(exc).__name__}: {exc}'})
print(json.dumps({'version': chematic.__version__, 'module': chematic.__file__, 'rows': rows}))
'''


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--rdkit', required=True)
    ap.add_argument('--arm', action='append', required=True, help='name=site-packages path')
    ap.add_argument('--sample', type=int, default=500)
    ap.add_argument('--output', type=Path, required=True)
    args = ap.parse_args()
    sys.path.insert(0, args.rdkit)
    from rdkit import Chem, RDLogger, rdBase
    from rdkit.Chem import AllChem
    RDLogger.DisableLog('rdApp.*')
    lines = [line.split()[0] for line in CORPUS.read_text().splitlines() if line.strip()]
    cases, excluded = [], []
    for index, smiles in enumerate(random.Random(7).sample(lines, args.sample)):
        mol = Chem.MolFromSmiles(smiles)
        if mol is None or len(Chem.GetMolFrags(mol)) != 1:
            excluded.append({'index': index, 'smiles': smiles, 'reason': 'parse_or_fragments'})
            continue
        if not any(b.GetIsAromatic() for b in mol.GetBonds()):
            excluded.append({'index': index, 'smiles': smiles, 'reason': 'no_aromatic_bonds'})
            continue
        Chem.RemoveStereochemistry(mol)
        AllChem.Compute2DCoords(mol)
        sdf = Chem.MolToMolBlock(mol, kekulize=False) + '$$$$\n'
        source = Chem.MolFromMolBlock(sdf, removeHs=False)
        if source is None:
            excluded.append({'index': index, 'smiles': smiles, 'reason': 'rdkit_source_sanitize'})
            continue
        Chem.RemoveStereochemistry(source)
        original = Chem.MolToSmiles(mol, isomericSmiles=True)
        reference = Chem.MolToSmiles(source, isomericSmiles=True)
        cases.append({'index': index, 'smiles': smiles, 'original': original,
                      'reference': reference, 'sdf': sdf})
    result = {'python': sys.version, 'platform': platform.platform(), 'rdkit': rdBase.rdkitVersion,
              'rdkit_path': rdBase.__file__, 'corpus_sha256': hashlib.sha256(CORPUS.read_bytes()).hexdigest(),
              'sample': args.sample, 'sample_seed': 7, 'excluded': excluded,
              'cases': [{k: v for k, v in row.items() if k != 'sdf'} for row in cases], 'arms': {}}
    with tempfile.TemporaryDirectory() as tmp:
        inp = Path(tmp) / 'source.json'
        inp.write_text(json.dumps(cases))
        for spec in args.arm:
            name, path = spec.split('=', 1)
            if not name or not path or name in result['arms']:
                ap.error('arms must have unique nonempty names and paths')
            proc = subprocess.run([sys.executable, '-c', ARM, path, str(inp)], check=True,
                                  capture_output=True, text=True)
            arm = json.loads(proc.stdout.strip().splitlines()[-1])
            if len(arm['rows']) != len(cases):
                raise ValueError(f'{name}: output count differs from input')
            for row, source in zip(arm['rows'], cases):
                if 'pdb' not in row:
                    continue
                pdb = row.pop('pdb')
                mol = Chem.MolFromPDBBlock(pdb, removeHs=False, proximityBonding=False)
                if mol is None:
                    row['error'] = 'RDKit could not sanitize PDB output'
                    continue
                Chem.RemoveStereochemistry(mol)
                row['smiles'] = Chem.MolToSmiles(mol, isomericSmiles=True)
                row['matches'] = row['smiles'] == source['reference']
            result['arms'][name] = arm
            print(name, 'matches', sum(row.get('matches', False) for row in arm['rows']), '/', len(cases),
                  'errors', sum('error' in row for row in arm['rows']))
    args.output.write_text(json.dumps(result, indent=1, allow_nan=False) + '\n')


if __name__ == '__main__':
    main()
