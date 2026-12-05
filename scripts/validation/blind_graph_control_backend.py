#!/usr/bin/env python3
"""Exercise a separate, pinned screening backend using synthetic molecules only."""
import argparse
import hashlib
import json
import platform
import sys
import zipfile
from pathlib import Path

import rdkit
from rdkit import Chem, rdBase
from rdkit.Chem.Scaffolds import MurckoScaffold
from blind_sdf_graph import graph_keys, classify_overlap

WHEEL_SHA256 = '179d528fa88dd9fbbab31c4c0536546010db970fd784fbdf5e2379c36254dfb5'
VERSION = '2026.03.3'
CONTROLS = (
    ('CCO', ''), ('c1ccccc1', 'c1ccccc1'), ('CCc1ccncc1', 'c1ccncc1'),
    ('O=C(O)c1ccccc1', 'c1ccccc1'), ('O=C1CCCCC1', 'O=C1CCCCC1'),
    ('C1CCCCC1', 'C1CCCCC1'), ('c1ccc2ccccc2c1', 'c1ccc2ccccc2c1'),
    ('c1ccccc1CCc1ccccc1', 'c1ccc(CCc2ccccc2)cc1'),
    ('C1CCC2(CC1)CCCC2', 'C1CCC2(CC1)CCCC2'), ('C1CC1C=O', 'C1CC1'),
    ('C1CC1C(=O)N', 'C1CC1'), ('O=C1NC=CC=C1', 'O=c1cccc[nH]1'),
)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def verify_wheel(path):
    if digest(path.read_bytes()) != WHEEL_SHA256 or rdBase.rdkitVersion != VERSION:
        raise ValueError('unexpected screening wheel or version')
    root = Path(rdkit.__file__).resolve().parent
    checked = {}
    with zipfile.ZipFile(path) as wheel:
        names = sorted(n for n in wheel.namelist() if n.startswith('rdkit/') and
                       n.endswith(('.py', '.so', '.dylib')))
        if not names or not any(n.endswith('.so') for n in names):
            raise ValueError('missing package files')
        for name in names:
            member = name.removeprefix('rdkit/')
            local = (root / member).resolve()
            if not local.is_relative_to(root) or digest(local.read_bytes()) != digest(wheel.read(name)):
                raise ValueError('screening package differs from wheel: ' + member)
            checked[member] = digest(wheel.read(name))
    return checked


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--wheel', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    checked = verify_wheel(args.wheel)
    rows = []
    keys = []
    for smiles, expected in CONTROLS:
        mol = Chem.MolFromSmiles(smiles)
        actual = MurckoScaffold.MurckoScaffoldSmiles(mol=mol, includeChirality=False)
        if actual != expected:
            raise ValueError('synthetic scaffold mismatch: ' + smiles)
        original = graph_keys(mol)
        reverse = graph_keys(Chem.RenumberAtoms(mol, list(reversed(range(mol.GetNumAtoms())))))
        if original != reverse or original['scaffold_status'] != ('ok' if expected else 'empty'):
            raise ValueError('synthetic graph key mismatch: ' + smiles)
        keys.append(original)
        rows.append({'smiles': smiles, 'expected_scaffold': expected, 'actual_scaffold': actual,
                     'graph_keys': original, 'reverse_atom_order_keys_equal': True})
    if classify_overlap(keys[1], [keys[3]], exposure_complete=False)['status'] != 'excluded_overlap':
        raise ValueError('shared scaffold was not excluded')
    if classify_overlap(keys[1], [keys[2]], exposure_complete=False)['status'] != 'unverified':
        raise ValueError('incomplete exposure was treated as complete')
    if classify_overlap(keys[1], [keys[2]], exposure_complete=True)['status'] != 'no_overlap_in_supplied_sources':
        raise ValueError('complete synthetic nonmatch failed')
    data = {'purpose': 'synthetic screening backend control only', 'rdkit_version': rdBase.rdkitVersion,
            'wheel_sha256': WHEEL_SHA256, 'platform': platform.platform(), 'python': sys.version,
            'checked_package_files': len(checked),
            'checked_package_file_hashes_sha256': digest(json.dumps(checked, sort_keys=True).encode()),
            'script_sha256': digest(Path(__file__).read_bytes()),
            'graph_module_sha256': digest(Path(__file__).with_name('blind_sdf_graph.py').read_bytes()),
            'source_independence_attested': False, 'exposure_inventory_complete': False,
            'sealed_evaluation_ready': False, 'controls': rows}
    args.output.write_text(json.dumps(data, indent=2, sort_keys=True) + '\n')
    print(f'{len(rows)} synthetic controls passed; checked {len(checked)} package files; sealed evaluation not ready')


if __name__ == '__main__':
    main()
