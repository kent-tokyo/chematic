#!/usr/bin/env python3
"""Exercise the source-built fill API on the 16 exposed discordant inputs."""
import glob
import gzip
import hashlib
import json
import os
import platform
import sys
from pathlib import Path

import chematic
from rdkit import Chem, rdBase
from rdkit.Chem import rdMolAlign


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def main():
    if chematic.__version__ != '1.3.0' or rdBase.rdkitVersion != '2026.09.3':
        raise ValueError('requires the candidate 1.3.0 source wheel and RDKit 2026.09.3')
    inputs = []
    for p in sorted(glob.glob(str(Path(sys.argv[1]) / 'seed42-shard*.json*'))):
        with (gzip.open(p, 'rt') if p.endswith('.gz') else open(p)) as f:
            inputs.extend(json.load(f)['rows'])
    sdf = Path('validation/benchmark_corpora/pdb-recent-ligands-2026h2-v1.sdf')
    refs = {m.GetProp('_Name'): m for m in Chem.SDMolSupplier(str(sdf)) if m is not None}
    selected = []
    for row in inputs:
        a, b = (row['arms'][arm] for arm in ('rdkit-v3-postmin10', 'chematic-compact10'))
        if a['outcome'] == b['outcome'] == 'ok' and (min(a['rms_optimized']) <= 1) != (min(b['rms_optimized']) <= 1):
            selected.append(row)
    if len(inputs) != 300 or len(selected) != 16:
        raise ValueError('unexpected exposed inputs')
    extension = next(Path(chematic.__file__).parent.glob('*.so'))
    meta = {'record': 'metadata', 'input_count': len(inputs), 'selected_count': len(selected),
            'script_sha256': sha(__file__), 'sdf_sha256': sha(sdf), 'extension_sha256': sha(extension),
            'python': sys.version, 'platform': platform.platform(), 'rdkit': rdBase.rdkitVersion,
            'rayon_num_threads': os.environ.get('RAYON_NUM_THREADS')}
    with Path(sys.argv[2]).open('x') as stream:
        stream.write(json.dumps(meta) + '\n')
        stream.flush()
        for index, row in enumerate(selected):
            out = {'record': 'row', 'name': row['name'], 'smiles': row['smiles']}
            try:
                mol = chematic.from_smiles(row['smiles']).add_hydrogens()
                filled = mol.compact_conformer_ensemble_with_fill(
                    10, candidates=50, rms_threshold=1.0, fill_rms_threshold=0.5,
                    random_seed=42, max_iters=500)
                heavy = Chem.MolFromSmiles(row['smiles'])
                scores = []
                for conf in filled['conformers']:
                    m = Chem.Mol(heavy)
                    c = Chem.Conformer(m.GetNumAtoms())
                    for i, p in enumerate(conf['coordinates'][:m.GetNumAtoms()]):
                        c.SetAtomPosition(i, p)
                    m.AddConformer(c)
                    scores.append(rdMolAlign.GetBestRMS(m, refs[row['name']], maxMatches=2000))
                primary_best = min(scores[:filled['primary_count']])
                original = min(row['arms']['chematic-compact10']['rms_optimized'])
                if abs(primary_best - original) > 1e-6:
                    raise ValueError(f'primary result differs from original: {primary_best} / {original}')
                out.update({'outcome': 'ok', 'ensemble': filled, 'scores': scores,
                            'primary_best': primary_best, 'fill_best': min(scores), 'original_best': original})
            except Exception as exc:
                out.update({'outcome': 'error', 'error': f'{type(exc).__name__}: {exc}'})
            stream.write(json.dumps(out) + '\n')
            stream.flush()
            print(f'{index + 1}/{len(selected)} {row["name"]} {out["outcome"]}', flush=True)


if __name__ == '__main__':
    main()
