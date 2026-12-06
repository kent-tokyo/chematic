#!/usr/bin/env python3
"""Compare synthetic CX zero bonds against RDKit on the exposed 10k corpus."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import platform
import sys

import chematic
from rdkit import Chem, RDLogger, rdBase

CORPUS_HASH = 'f48777e96f74738336f47f682fbff5af6775a3474fe25daa28b595340feee95f'

def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('corpus', type=Path)
    p.add_argument('output', type=Path)
    args = p.parse_args()
    if digest(args.corpus) != CORPUS_HASH:
        p.error('unexpected corpus hash')
    RDLogger.DisableLog('rdApp.*')
    lines = args.corpus.read_text().splitlines()
    if len(lines) != 10000:
        p.error('expected exactly 10000 source rows')
    rows = []
    for i, smiles in enumerate(lines):
        molecule = Chem.MolFromSmiles(smiles)
        if molecule is None:
            rows.append({'i': i, 'result': 'input_error'})
            continue
        bonds = [b.GetIdx() for b in molecule.GetBonds() if b.GetBondType() == Chem.BondType.SINGLE]
        if not bonds:
            rows.append({'i': i, 'result': 'no_single'})
            continue
        bond_index = bonds[i % len(bonds)]
        molecule.GetBondWithIdx(bond_index).SetBondType(Chem.BondType.ZERO)
        try:
            cx = Chem.MolToCXSmiles(molecule, canonical=False)
            before = Chem.MolFromSmiles(cx)
            if before is None:
                rows.append({'i': i, 'result': 'rdkit_source_fail', 'input': cx})
                continue
            try:
                output = chematic.normalize_cxsmiles_wavy_checked(cx)
            except Exception as error:
                rows.append({'i': i, 'result': 'refused', 'input': cx, 'error': str(error)})
                continue
            after = Chem.MolFromSmiles(output)
            if after is None:
                rows.append({'i': i, 'result': 'rdkit_output_fail', 'input': cx, 'output': output})
                continue
            expected, actual = Chem.MolToCXSmiles(before), Chem.MolToCXSmiles(after)
            rows.append({'i': i, 'result': 'match' if expected == actual else 'mismatch',
                         'input': cx, 'output': output, 'expected': expected, 'actual': actual})
        except Exception as error:
            rows.append({'i': i, 'result': 'error', 'error': f'{type(error).__name__}: {error}'})
    result = {'corpus_sha256': CORPUS_HASH, 'script_sha256': digest(__file__),
              'chematic_extension_sha256': digest(chematic.chematic.__file__),
              'rdkit_extension_sha256': digest(rdBase.__file__), 'rdkit': rdBase.rdkitVersion,
              'chematic': chematic.__version__, 'python': sys.version, 'platform': platform.platform(),
              'counts': dict(Counter(row['result'] for row in rows)), 'rows': rows}
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    print(json.dumps(result['counts'], sort_keys=True))

if __name__ == '__main__':
    main()
