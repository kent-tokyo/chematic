#!/usr/bin/env python3
"""Compare first accepted metric embeddings, before ETKDG minimization."""
import argparse
import gzip
import hashlib
import json
import platform
import subprocess
import sys
import zipfile
from pathlib import Path

import numpy as np
import rdkit
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import AllChem


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--probe', type=Path, required=True)
    parser.add_argument('--reference-wheel', type=Path, required=True)
    parser.add_argument('--sample', type=Path, required=True, help='earlier full-embedding JSON gzip')
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    root = Path(rdkit.__file__).resolve().parent
    verified = {}
    with zipfile.ZipFile(args.reference_wheel) as wheel:
        for name in ('Chem/rdchem.so', 'Chem/rdDistGeom.so',
                     '.dylibs/libRDKitForceFieldHelpers.1.dylib',
                     '.dylibs/libRDKitDistGeomHelpers.1.dylib'):
            expected = hashlib.sha256(wheel.read('rdkit/' + name)).hexdigest()
            if sha(root / name) != expected:
                raise ValueError(f'RDKit binary differs from wheel: {name}')
            verified[name] = expected
    with gzip.open(args.sample, 'rt') as source:
        previous = json.load(source)
    if not (previous['basic'] and previous['experimental'] and previous['macro']
            and not previous['small']):
        raise ValueError('source sample must use the default basic/experimental settings')
    RDLogger.DisableLog('rdApp.*')
    output = {'platform': platform.platform(), 'python': sys.version,
              'rdkit': rdBase.rdkitVersion, 'rdkit_wheel_sha256': sha(args.reference_wheel),
              'checked_rdkit_files': verified, 'probe_sha256': sha(args.probe),
              'script_sha256': sha(__file__), 'source_sha256': sha(args.sample),
              'embed_seed': previous['embed_seed'], 'rows': []}
    with subprocess.Popen([str(args.probe)], stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                          text=True, bufsize=1) as child:
        for item in previous['rows']:
            smiles = item['smiles']
            mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
            params = AllChem.ETKDGv3()
            params.ETversion = 4
            params.useLegacyImplementation = True
            params.randomSeed = previous['embed_seed']
            params.onlyInitialEmbedding = True
            params.trackFailures = True
            code = AllChem.EmbedMolecule(mol, params)
            initial_failures = list(params.GetFailureCounts())
            params.onlyInitialEmbedding = False
            full_code = AllChem.EmbedMolecule(mol, params)
            full_failures = list(params.GetFailureCounts())
            if (full_code != 0) != ('rdkit_error' in item):
                raise ValueError('RDKit full-embedding outcome differs from source sample')
            params.onlyInitialEmbedding = True
            if AllChem.EmbedMolecule(mol, params) != code:
                raise ValueError('RDKit initial embedding is not repeatable')
            child.stdin.write(json.dumps({'smiles': smiles, 'seed': params.randomSeed,
                                          'initial': True, 'basic': True}) + '\n')
            child.stdin.flush()
            line = child.stdout.readline()
            if not line:
                raise RuntimeError('probe exited unexpectedly')
            trial = json.loads(line)
            row = {'index': item['index'], 'smiles': smiles,
                   'rdkit_initial_failure_counts': initial_failures,
                   'rdkit_full_failure_counts': full_failures,
                   'full_rmsd_A': item.get('rmsd_heavy_fixed_A'),
                   'full_max_delta_A': item.get('max_unaligned_delta_A')}
            if code != 0:
                row['rdkit_error'] = 'initial embedding failed'
            if 'error' in trial:
                row['chematic_error'] = trial['error']
            elif code == 0:
                if trial['atom_numbers'] != [a.GetAtomicNum() for a in mol.GetAtoms()]:
                    raise ValueError('indexed atom numbers differ')
                edges = sorted([min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()),
                                max(b.GetBeginAtomIdx(), b.GetEndAtomIdx())] for b in mol.GetBonds())
                if sorted(trial['bonds']) != edges:
                    raise ValueError('indexed bonds differ')
                a = np.asarray(trial['coords'])
                b = np.asarray(mol.GetConformer().GetPositions())
                if a.shape != b.shape or not np.isfinite(a).all() or not np.isfinite(b).all():
                    raise ValueError('invalid coordinates')
                row['initial_max_delta_A'] = float(np.max(np.abs(a-b)))
            output['rows'].append(row)
        child.stdin.close()
        if child.wait() != 0:
            raise RuntimeError('probe failed')
    args.output.write_text(json.dumps(output, indent=1, allow_nan=False) + '\n')
    rows = output['rows']
    print(len(rows), 'processed;', sum('rdkit_error' in r for r in rows), 'RDKit failures;',
          sum('chematic_error' in r for r in rows), 'chematic failures;',
          sum(r.get('initial_max_delta_A', float('inf')) < 0.01 for r in rows), 'within 0.01 Å')


if __name__ == '__main__':
    main()
