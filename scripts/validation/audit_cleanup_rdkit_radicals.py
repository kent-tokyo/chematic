#!/usr/bin/env python3
"""Trace RDKit Cleanup SMILES formula through isolated radical assignment.

This post-hoc diagnostic runs two pinned RDKit macOS wheels on 47 previously
exposed cases. A preserved formula is not a complete structure or chemistry
correctness check.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import zipfile

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / 'validation/results/cleanup47-rdkit-2025-2026-12-09'
WHEELS = {
    '2025.09.3': 'b3fae0bb33296426c33d7094bd5cd1bb754047c6ace0461c182457f8e5e48b4b',
    '2026.03.6': 'e16c467cb254a223e59a0cf81358c6b39da15a99d2909170d693e95778fddb41',
}


def sha(data):
    return hashlib.sha256(data).hexdigest()


def verify_wheel(wheel, site, expected):
    if sha(wheel.read_bytes()) != expected:
        raise ValueError('unexpected RDKit wheel hash')
    count = 0
    with zipfile.ZipFile(wheel) as archive:
        for name in archive.namelist():
            if name.endswith('/') or name.endswith('.dist-info/RECORD'):
                continue
            path = site / name
            if not path.is_file() or path.read_bytes() != archive.read(name):
                raise ValueError(f'installed wheel file mismatch: {name}')
            count += 1
    return count


def worker(expected):
    from rdkit import Chem, RDLogger, rdBase
    from rdkit.Chem import rdMolDescriptors
    from rdkit.Chem.MolStandardize import rdMolStandardize

    if rdBase.rdkitVersion != expected:
        raise ValueError('unexpected loaded RDKit version')
    RDLogger.DisableLog('rdApp.*')
    cases = json.loads((DATA / 'results.json').read_bytes())['cases']
    if len(cases) != 47:
        raise ValueError('unexpected record count')

    def properties(mol):
        if mol is None:
            return None
        return {'formula': rdMolDescriptors.CalcMolFormula(mol),
                'radical_electrons': sum(a.GetNumRadicalElectrons() for a in mol.GetAtoms())}

    def stage(mol):
        text = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)
        return {'smiles': text, 'in_memory': properties(mol),
                'reparsed': properties(Chem.MolFromSmiles(text))}

    rows = []
    for case in cases:
        mol = Chem.MolFromSmiles(case['input'])
        if mol is None:
            raise ValueError(f"input parse failure: {case['index']}")
        mol = rdMolStandardize.Cleanup(mol)
        raw = stage(mol)
        if expected == '2025.09.3' and raw['smiles'] != case['expected']:
            raise ValueError(f"output differs from prior audit: {case['index']}")
        findrad_mol = Chem.Mol(mol)
        Chem.SanitizeMol(findrad_mol, sanitizeOps=Chem.SanitizeFlags.SANITIZE_FINDRADICALS)
        findrad = stage(findrad_mol)
        full_mol = Chem.Mol(mol)
        Chem.SanitizeMol(full_mol)
        full = stage(full_mol)
        rows.append({'index': case['index'], 'raw': raw, 'find_radicals_only': findrad,
                     'full_sanitize': full})
    print(json.dumps({'version': rdBase.rdkitVersion, 'rows': rows}))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--worker', choices=tuple(WHEELS))
    ap.add_argument('--rdkit-2025-wheel', type=Path)
    ap.add_argument('--rdkit-2025-site', type=Path)
    ap.add_argument('--rdkit-2026-wheel', type=Path)
    ap.add_argument('--rdkit-2026-site', type=Path)
    ap.add_argument('--output', type=Path)
    args = ap.parse_args()
    if args.worker:
        worker(args.worker)
        return
    if any(x is None for x in (args.rdkit_2025_wheel, args.rdkit_2025_site,
                                args.rdkit_2026_wheel, args.rdkit_2026_site, args.output)):
        ap.error('both wheels, both sites and output are required')
    arms = [('2025.09.3', args.rdkit_2025_wheel, args.rdkit_2025_site),
            ('2026.03.6', args.rdkit_2026_wheel, args.rdkit_2026_site)]
    results = {}
    for version, wheel, site in arms:
        verified = verify_wheel(wheel, site, WHEELS[version])
        env = dict(os.environ, PYTHONPATH=str(site.resolve()))
        process = subprocess.run([sys.executable, '-s', __file__, '--worker', version], env=env,
                                 capture_output=True, text=True, check=True, timeout=120)
        out = json.loads(process.stdout)
        if out['version'] != version or len(out['rows']) != 47:
            raise ValueError('unexpected worker result')
        results[version] = {'wheel_sha256': WHEELS[version], 'wheel_files_verified': verified,
                            'rows': out['rows']}
    report = {'scope': 'post-hoc radical-assignment probe on 47 exposed Cleanup records',
              'cases_sha256': sha((DATA / 'results.json').read_bytes()),
              'prior_formula_audit_sha256': sha((DATA / 'serialization-formula.json').read_bytes()),
              'driver_sha256': sha(Path(__file__).read_bytes()), 'versions': results}
    args.output.write_text(json.dumps(report, indent=2) + '\n', encoding='utf-8')


if __name__ == '__main__':
    main()
