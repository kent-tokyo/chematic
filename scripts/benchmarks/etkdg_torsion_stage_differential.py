#!/usr/bin/env python3
"""Relate experimental torsion preferences to a fixed wheel-parity sample."""
import argparse
import hashlib
import json
import platform
import sys
from pathlib import Path

import chematic
import numpy as np
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import AllChem, rdDistGeom


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--bounds', required=True, type=Path)
    parser.add_argument('--output', required=True, type=Path)
    args = parser.parse_args()
    RDLogger.DisableLog('rdApp.*')
    original = args.bounds.read_bytes()
    bounds = json.loads(original)
    rows = bounds['cases']
    if any('error' in row for row in rows):
        raise ValueError('bounds input includes failed cases')
    census = []
    for row in rows:
        mol = Chem.AddHs(Chem.MolFromSmiles(row['smiles']))
        torsions = rdDistGeom.GetExperimentalTorsions(mol, rdDistGeom.ETKDGv3())
        census.append({'index': row['index'], 'smiles': row['smiles'],
                       'coordinate_delta_A': row['max_coordinate_delta_A'],
                       'fifth': sum(t['V'][4] != 0 for t in torsions),
                       'sixth': sum(t['V'][5] != 0 for t in torsions),
                       'torsions': torsions})
    probes = []
    for index in (5, 78, 150, 497):
        row = next(item for item in rows if item['index'] == index)
        cmol = chematic.from_smiles(row['smiles']).add_hydrogens()
        for seed in (1, 2, 7, 42, 100):
            for exp, basic in ((False, False), (False, True), (True, True)):
                result = {'index': index, 'seed': seed, 'experimental_torsions': exp, 'basic_knowledge': basic}
                try:
                    mol = Chem.AddHs(Chem.MolFromSmiles(row['smiles']))
                    if [a[1] for a in cmol.atom_table] != [a.GetAtomicNum() for a in mol.GetAtoms()]:
                        raise ValueError('atom identity mismatch')
                    if sorted(tuple(sorted(b[:2])) for b in cmol.bond_table) != sorted(
                            tuple(sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))) for b in mol.GetBonds()):
                        raise ValueError('connectivity mismatch')
                    params = AllChem.ETKDGv3()
                    params.randomSeed = seed
                    params.useExpTorsionAnglePrefs = exp
                    params.useBasicKnowledge = basic
                    if AllChem.EmbedMolecule(mol, params) != 0:
                        raise ValueError('RDKit embedding failed')
                    ref = mol.GetConformer().GetPositions()
                    coords = np.asarray(cmol.rdkit_embed(random_seed=seed,
                        use_exp_torsion_angle_prefs=exp, use_basic_knowledge=basic))
                    if coords.shape != ref.shape or not np.isfinite(coords).all():
                        raise ValueError('invalid coordinates')
                    result['max_delta_A'] = float(np.max(np.abs(coords - ref)))
                except Exception as exc:
                    result['error'] = f'{type(exc).__name__}: {exc}'
                probes.append(result)
    report = {'python': sys.version, 'platform': platform.platform(),
              'machine': platform.machine(), 'rdkit': rdBase.rdkitVersion,
              'chematic': chematic.__version__, 'rdkit_module': rdBase.__file__,
              'chematic_module': chematic.__file__, 'bounds_sha256': hashlib.sha256(original).hexdigest(),
              'census': census, 'probes': probes}
    meta = {key: value for key, value in report.items() if key not in ('census', 'probes')}
    header = json.dumps(meta, allow_nan=False, default=list)[:-1]
    groups = []
    for name in ('census', 'probes'):
        items = ',\n'.join(json.dumps(item, allow_nan=False, default=list) for item in report[name])
        groups.append(f'"{name}": [\n{items}\n]')
    args.output.write_text(header + ',\n' + ',\n'.join(groups) + '\n}\n')
    print('census', len(census), 'probes', len(probes), 'errors', sum('error' in p for p in probes))


if __name__ == '__main__':
    main()
