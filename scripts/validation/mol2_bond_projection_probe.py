#!/usr/bin/env python3
"""Inspect selected source and MOL2 bond types without RDKit sanitization."""
import argparse
import hashlib
import json
from pathlib import Path
import platform
import sys

import chematic
from rdkit import Chem, RDLogger, rdBase

SAMPLES = ('[NH3]->[Cu+2]', '[C]$[C]', '[C]~[C]')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    RDLogger.DisableLog('rdApp.*')
    rows = []
    for smiles in SAMPLES:
        source = Chem.MolFromSmiles(smiles, sanitize=False)
        output = chematic.convert(smiles, 'smi', 'mol2')
        reader = Chem.MolFromMol2Block(output, sanitize=False, removeHs=False)
        if source is None or reader is None or source.GetNumBonds() != 1:
            raise ValueError(f'could not parse diagnostic: {smiles}')
        rows.append({'smiles': smiles,
                     'source_bond_type': str(source.GetBondWithIdx(0).GetBondType()),
                     'mol2_bond_type': str(reader.GetBondWithIdx(0).GetBondType()),
                     'mol2_sha256': hashlib.sha256(output.encode()).hexdigest()})
    result = {'rows': rows, 'rdkit': rdBase.rdkitVersion, 'python': sys.version,
              'platform': platform.platform(),
              'extension_sha256': hashlib.sha256(Path(chematic.chematic.__file__).read_bytes()).hexdigest(),
              'script_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    print(json.dumps(rows, sort_keys=True))


if __name__ == '__main__':
    main()
