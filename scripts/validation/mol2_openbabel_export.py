#!/usr/bin/env python3
"""Export all charged molecules in the pinned corpus as individually named MOL2 records."""
import argparse
import hashlib
import json
from pathlib import Path

import chematic
from rdkit import Chem, RDLogger, rdBase

CORPUS_SHA256 = 'f48777e96f74738336f47f682fbff5af6775a3474fe25daa28b595340feee95f'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('corpus', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('manifest', type=Path)
    args = parser.parse_args()
    raw = args.corpus.read_bytes()
    if hashlib.sha256(raw).hexdigest() != CORPUS_SHA256:
        parser.error('unexpected corpus hash')
    RDLogger.DisableLog('rdApp.*')
    records, indices, rejected = [], [], []
    for i, smiles in enumerate(raw.decode('utf8').splitlines()):
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            raise ValueError(f'RDKit input parse failed: row {i}')
        if not any(a.GetFormalCharge() for a in mol.GetAtoms()):
            continue
        indices.append(i)
        try:
            text = chematic.convert(smiles, 'smi', 'mol2')
            lines = text.splitlines(keepends=True)
            if not lines or lines[0].strip() != '@<TRIPOS>MOLECULE':
                raise ValueError('missing MOL2 header')
            lines[1] = f'row_{i}\n'
            records.append(''.join(lines))
        except Exception as error:
            rejected.append({'index': i, 'error': str(error)})
    output = ''.join(records).encode()
    args.output.write_bytes(output)
    result = {'corpus_sha256': CORPUS_SHA256, 'rdkit': rdBase.rdkitVersion,
              'indices': indices, 'rejected': rejected,
              'extension_sha256': hashlib.sha256(Path(chematic.chematic.__file__).read_bytes()).hexdigest(),
              'mol2_sha256': hashlib.sha256(output).hexdigest()}
    args.manifest.write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    print(f'{len(indices)} selected, {len(rejected)} export failures')
    if rejected:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
