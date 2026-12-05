#!/usr/bin/env python3
"""Evaluate checked MMFF on relaxed beta-lactam conformers, same inputs per arm."""
import argparse
import gzip
import json
import math
import platform
import sys
from pathlib import Path

import chematic
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import AllChem

from etdg_v4_platinum_development import check_wheels, indexed_graph_equal, sha
from etdg_v4_sequential_differential import inferred, labels, stereo
from platinum_geometry import check_geometry, prepare_geometry_checks


def score(mol, coords, checks, expected):
    if len(coords) != mol.GetNumAtoms() or not all(math.isfinite(v) for p in coords for v in p):
        raise ValueError('invalid coordinates')
    return {'geometry': check_geometry(coords, checks), 'stereo': stereo(expected, inferred(mol, coords))}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--selection', type=Path, required=True)
    p.add_argument('--candidate-wheel', type=Path, required=True)
    p.add_argument('--rdkit-wheel', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--public-report', action='store_true', help='use public checked-MMFF report')
    a = p.parse_args()
    checked = check_wheels(a.candidate_wheel, a.rdkit_wheel)
    with gzip.open(a.selection, 'rt') as f:
        source = json.load(f)
    if (not a.public_report and source['candidate_wheel_sha256'] != sha(a.candidate_wheel)) or source['rdkit_wheel_sha256'] != sha(a.rdkit_wheel):
        p.error('selection wheel identity mismatch')
    geometry_path = Path('scripts/benchmarks/platinum_geometry.py')
    stereo_path = Path('scripts/validation/etdg_v4_sequential_differential.py')
    if source['geometry_sha256'] != sha(geometry_path) or source['stereo_sha256'] != sha(stereo_path):
        p.error('selection helper hashes differ from current helpers')
    selection = [r for r in source['rows'] if r.get('beta_lactam_centers') and 'excluded' not in r]
    if len(selection) != 34:
        raise ValueError('unexpected selection')
    RDLogger.DisableLog('rdApp.*')
    rows = []
    for old in selection:
        mol = Chem.AddHs(Chem.MolFromSmiles(old['canonical_smiles']))
        native = chematic.from_smiles(old['canonical_smiles']).add_hydrogens()
        if not indexed_graph_equal(native, mol):
            raise ValueError(f"{old['index']}: indexed graph mismatch")
        checks, expected = prepare_geometry_checks(mol), labels(mol)
        row = {'index': old['index'], 'smiles': old['canonical_smiles'], 'attempts': []}
        for previous in old['attempts']:
            seed = previous['seed']
            attempt = {'seed': seed}
            try:
                coords = native.etkdg_embed_corrected_relaxed_ring_nitrogen(random_seed=seed, et_version=4)
                attempt['embedded'] = score(mol, coords, checks, expected)
                if attempt['embedded'] != {k: previous['relaxed'][k] for k in ('geometry', 'stereo')}:
                    raise ValueError('selection embedding mismatch')
            except Exception as error:
                attempt['embedding_error'] = f'{type(error).__name__}: {error}'
                row['attempts'].append(attempt)
                continue
            try:
                if a.public_report:
                    report = native.optimize_embedded_mmff_checked_report([coords], max_mmff_iters=1000)
                    info = {k: report[k] for k in ('embedded', 'force_field_error', 'stereo_violated',
                                                   'stereo_unevaluable', 'invalid_coordinates')}
                    candidates = [(c['status'], c['energy'], c['coordinates'], c['force_field_error'], c['outcome'])
                                  for c in report['conformers']]
                else:
                    raw, embedded, field_error, violated, unevaluable, invalid = native._timed_optimize_embedded(
                        coords, max_mmff_iters=1000, repair_mmff_iters=0)
                    info = {'embedded': embedded, 'force_field_error': field_error, 'stereo_violated': violated,
                            'stereo_unevaluable': unevaluable, 'invalid_coordinates': invalid}
                    candidates = [(status, energy, result, error, None) for status, energy, result, error in raw]
                info['outputs'] = []
                for status, energy, result, error, outcome in candidates:
                    entry = {'status': status, 'outcome': outcome, 'energy': energy, 'force_field_error': error,
                             'equals_embedded': result == coords, **score(mol, result, checks, expected)}
                    if energy is not None:
                        ff = native.mmff_force_field(result)
                        _, gradient = ff.energy_gradient()
                        entry['max_gradient'] = max(abs(v) for point in gradient for v in point)
                    info['outputs'].append(entry)
                attempt['chematic'] = info
            except Exception as error:
                attempt['chematic_error'] = f'{type(error).__name__}: {error}'
            try:
                tmp = Chem.Mol(mol)
                conf = Chem.Conformer(mol.GetNumAtoms())
                conf.Set3D(True)
                for i, xyz in enumerate(coords):
                    conf.SetAtomPosition(i, xyz)
                tmp.AddConformer(conf)
                properties = AllChem.MMFFGetMoleculeProperties(tmp)
                if properties is None:
                    attempt['rdkit'] = {'status': 'unavailable'}
                else:
                    ff = AllChem.MMFFGetMoleculeForceField(tmp, properties)
                    before = ff.CalcEnergy()
                    status = ff.Minimize(maxIts=1000)
                    energy = ff.CalcEnergy()
                    optimized = tmp.GetConformer().GetPositions().tolist()
                    gradient = ff.CalcGrad()
                    attempt['rdkit'] = {'status': status, 'energy_before': before, 'energy_after': energy,
                                        'max_gradient': max(abs(v) for v in gradient),
                                        **score(mol, optimized, checks, expected)}
            except Exception as error:
                attempt['rdkit_error'] = f'{type(error).__name__}: {error}'
            row['attempts'].append(attempt)
        rows.append(row)
    output = {'selection_sha256': sha(a.selection), 'script_sha256': sha(__file__),
              'candidate_wheel_sha256': sha(a.candidate_wheel), 'rdkit_wheel_sha256': sha(a.rdkit_wheel),
              'checked_rdkit_files': checked, 'platform': platform.platform(), 'python': sys.version,
              'rdkit': rdBase.rdkitVersion, 'max_mmff_iters': 1000, 'public_report': a.public_report,
              'geometry_sha256': sha(geometry_path), 'stereo_sha256': sha(stereo_path),
              'graph_helper_sha256': sha(Path('scripts/validation/etdg_v4_platinum_development.py')), 'rows': rows}
    a.output.write_text(json.dumps(output, indent=1, allow_nan=False) + '\n')
    print('molecules', len(rows), 'attempts', sum(len(r['attempts']) for r in rows))


if __name__ == '__main__':
    main()
