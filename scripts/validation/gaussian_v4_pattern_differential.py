#!/usr/bin/env python3
"""Compare Gaussian experimental pattern matching with the pinned RDKit wheel."""
import argparse
import hashlib
import json
import platform
import random
import subprocess
import sys
from pathlib import Path

from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import rdDistGeom

ROOT = Path(__file__).resolve().parents[2]
CORPUS = ROOT / 'validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi'


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--probe', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--sample', type=int, default=500)
    p.add_argument('--sample-seed', type=int, default=7)
    p.add_argument('--exclude-seed', type=int)
    p.add_argument('--max-atoms', type=int, default=256)
    args = p.parse_args()
    RDLogger.DisableLog('rdApp.*')
    corpus = [line.split()[0] for line in CORPUS.read_text().splitlines() if line.strip()]
    if args.exclude_seed is not None:
        old = set(random.Random(args.exclude_seed).sample(corpus, args.sample))
        corpus = [x for x in corpus if x not in old]
    sampled = random.Random(args.sample_seed).sample(corpus, args.sample)
    metadata = {'python': sys.version, 'platform': platform.platform(), 'rdkit': rdBase.rdkitVersion,
                'rdkit_module': Chem.__file__, 'corpus_sha256': digest(CORPUS),
                'probe_sha256': digest(args.probe), 'script_sha256': digest(Path(__file__)),
                'sample': args.sample, 'sample_seed': args.sample_seed,
                'exclude_seed': args.exclude_seed, 'max_atoms': args.max_atoms,
                'rows': [], 'excluded': []}
    with subprocess.Popen([str(args.probe)], stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                          text=True, bufsize=1) as process:
        for index, smiles in enumerate(sampled):
            mol = Chem.MolFromSmiles(smiles)
            if mol is None or len(Chem.GetMolFrags(mol)) != 1:
                metadata['excluded'].append({'index': index, 'smiles': smiles, 'reason': 'parse_or_fragments'})
                continue
            mol = Chem.AddHs(mol)
            if mol.GetNumAtoms() > args.max_atoms:
                metadata['excluded'].append({'index': index, 'smiles': smiles, 'reason': 'max_atoms'})
                continue
            process.stdin.write(smiles + '\n')
            process.stdin.flush()
            result = json.loads(process.stdout.readline())
            row = {'index': index, 'smiles': smiles}
            try:
                if 'error' in result:
                    raise ValueError(result['error'])
                if result['atom_numbers'] != [a.GetAtomicNum() for a in mol.GetAtoms()]:
                    raise ValueError('atom identities differ')
                edges = [[min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()),
                          max(b.GetBeginAtomIdx(), b.GetEndAtomIdx())] for b in mol.GetBonds()]
                if result['bonds'] != edges:
                    raise ValueError('indexed bond order differs')
                row['modes'] = []
                for mode in result['modes']:
                    expected = rdDistGeom.GetExperimentalTorsions(
                        mol, True, mode['small'], mode['macro'], False, 4)
                    reference = [{k: list(v) if k in ('atomIndices', 'heights', 'positions', 'widths') else v
                                  for k, v in item.items()} for item in expected]
                    row['modes'].append({'small': mode['small'], 'macro': mode['macro'],
                                         'rdkit': reference, 'chematic': mode['matches'],
                                         'equal': reference == mode['matches']})
            except Exception as exc:
                row['error'] = f'{type(exc).__name__}: {exc}'
            metadata['rows'].append(row)
        process.stdin.close()
        if process.wait() != 0:
            raise RuntimeError('probe exited unsuccessfully')
    args.output.write_text(json.dumps(metadata, indent=1, allow_nan=False) + '\n')
    print(f"{len(metadata['rows'])} compared, {len(metadata['excluded'])} excluded, "
          f"{sum('error' in r for r in metadata['rows'])} errors, "
          f"{sum(not m['equal'] for r in metadata['rows'] for m in r.get('modes', []))} mode mismatches")


if __name__ == '__main__':
    main()
