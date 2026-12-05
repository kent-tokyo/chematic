#!/usr/bin/env python3
"""Compare checked conformer output with MMFF energies at returned positions."""
import argparse
import hashlib
import json
import platform
import random
import sys
from pathlib import Path
import chematic

CORPUS = Path(__file__).resolve().parents[2] / 'validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', required=True, type=Path)
    parser.add_argument('--sample', type=int, default=60)
    args = parser.parse_args()
    smiles = [line.split()[0] for line in CORPUS.read_text().splitlines() if line.strip()]
    cases = []
    for index, text in enumerate(random.Random(7).sample(smiles, args.sample)):
        item = {'index': index, 'smiles': text}
        if '.' in text:
            item['excluded'] = 'fragments'
        else:
            try:
                mol = chematic.from_smiles(text).add_hydrogens()
                outputs = mol.etkdg_embed_multiple_confs_mmff_corrected(
                    4, random_seed=42, max_mmff_iters=200, mmff_unavailable='error')
                item['conformers'] = [
                    {'status': status, 'energy': energy,
                     'direct_energy': mol.rdkit_mmff_energy(coords), 'coords': coords}
                    for status, energy, coords in outputs
                ]
            except Exception as exc:
                item['excluded'] = f'{type(exc).__name__}: {exc}'
        cases.append(item)
    result = {'python': sys.version, 'platform': platform.platform(),
              'chematic': chematic.__version__, 'module': chematic.__file__,
              'corpus_sha256': hashlib.sha256(CORPUS.read_bytes()).hexdigest(),
              'sample': args.sample, 'sample_seed': 7, 'embed_seed': 42, 'cases': cases}
    metadata = {key: value for key, value in result.items() if key != 'cases'}
    header = json.dumps(metadata, allow_nan=False)[:-1]
    encoded_cases = ',\n'.join(json.dumps(case, allow_nan=False) for case in cases)
    args.output.write_text(header + ',\n "cases": [\n' + encoded_cases + '\n]}\n')
    print('molecules', sum('conformers' in c for c in cases),
          'conformers', sum(len(c.get('conformers', [])) for c in cases),
          'excluded', sum('excluded' in c for c in cases))


if __name__ == '__main__':
    main()
