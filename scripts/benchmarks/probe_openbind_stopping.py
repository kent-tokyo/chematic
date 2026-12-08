#!/usr/bin/env python3
"""Post-hoc same-start probe of the 2025/2026 BFGS convergence formula.

The first ten OpenBind records are diagnostic examples, not a holdout. Both
optimizers start from exactly the same RDKit-generated coordinates; both final
structures are scored with the same RDKit 2025.09.3 MMFF94 force field.
"""
import argparse
import hashlib
import importlib.util
import json
import math
import os
from pathlib import Path
import subprocess
import sys

import rdkit
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

ROOT = Path(__file__).resolve().parents[2]
BASELINE = ROOT / 'validation/results/openbind-3d-2026-12-09/results.json'
SPEC = importlib.util.spec_from_file_location('openbind', ROOT / 'scripts/benchmarks/bench_openbind_frozen.py')
OPENBIND = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(OPENBIND)
CHILD = '''import json, sys, chematic
job = json.load(sys.stdin)
mol = chematic.from_smiles(job['smiles']).add_hydrogens()
status, energy, coords = mol.rdkit_mmff_optimize(job['coords'], max_iters=1000)
print(json.dumps({'status': status, 'energy': energy, 'coords': coords,
                  'version': chematic.__version__}))
'''


def score(mol, props):
    force_field = AllChem.MMFFGetMoleculeForceField(mol, props)
    energy, grad = force_field.CalcEnergy(), force_field.CalcGrad()
    conf = mol.GetConformer()
    coords = [v for i in range(mol.GetNumAtoms()) for v in conf.GetAtomPosition(i)]
    # Both source versions scale a small raw gradient by 0.1 before this test.
    # Fail instead of using that simplification when the additional scaling path
    # would have applied.
    if max(map(abs, grad), default=0.0) > 100:
        raise ValueError('gradient requires additional scaling')
    numerator = max((abs(0.1*g) * max(abs(x), 1.0) for g, x in zip(grad, coords)), default=0.0)
    values = {'energy_kcal_mol': energy,
              'gradient_l2_kcal_mol_angstrom': math.sqrt(sum(g*g for g in grad)),
              'test_2025': numerator / max(energy * 0.1, 1.0),
              'test_2026': numerator / max(abs(energy) * 0.1, 1.0)}
    if not all(math.isfinite(x) for x in values.values()):
        raise ValueError('non-finite score')
    return values


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--wheel', type=Path, required=True)
    ap.add_argument('--chematic-site', type=Path, required=True)
    ap.add_argument('--output', type=Path, required=True)
    args = ap.parse_args()
    if rdkit.__version__ != '2025.09.3':
        raise ValueError('expected RDKit 2025.09.3')
    RDLogger.DisableLog('rdApp.*')
    verified = OPENBIND.verify_wheel(args.wheel, args.chematic_site)
    baseline_bytes = BASELINE.read_bytes()
    baseline = json.loads(baseline_bytes)
    if baseline['protocol_commit'] != 'e7b206e1' or len(baseline['rows']) != 76:
        raise ValueError('unexpected baseline')
    rows = []
    for row in baseline['rows'][:10]:
        smiles = row['scored_smiles']
        mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
        params = AllChem.ETKDGv3()
        params.randomSeed = 42
        params.numThreads = 1
        if AllChem.EmbedMolecule(mol, params) != 0:
            raise ValueError('embedding failed')
        original = [list(mol.GetConformer().GetAtomPosition(i)) for i in range(mol.GetNumAtoms())]
        env = dict(os.environ, PYTHONPATH=str(args.chematic_site.resolve()), RAYON_NUM_THREADS='1')
        proc = subprocess.run([sys.executable, '-s', '-c', CHILD],
                              input=json.dumps({'smiles': smiles, 'coords': original}),
                              capture_output=True, text=True, check=True, timeout=45, env=env)
        candidate = json.loads(proc.stdout)
        if candidate['version'] != '1.3.3' or len(candidate['coords']) != mol.GetNumAtoms():
            raise ValueError('candidate version or atom count mismatch')
        props = AllChem.MMFFGetMoleculeProperties(mol, mmffVariant='MMFF94')
        if props is None:
            raise ValueError('MMFF94 parameters missing')
        status = AllChem.MMFFGetMoleculeForceField(mol, props).Minimize(maxIts=1000)
        reference = {'status': status, **score(mol, props)}
        for i, coord in enumerate(candidate['coords']):
            mol.GetConformer().SetAtomPosition(i, coord)
        candidate_score = {'status': candidate['status'], **score(mol, props),
                           'optimizer_reported_energy_kcal_mol': candidate['energy']}
        rows.append({'source': row['source'], 'chematic': candidate_score, 'rdkit': reference})
    report = {'scope': 'post-hoc same-start diagnostic, first 10 exposed OpenBind records',
              'baseline_sha256': hashlib.sha256(baseline_bytes).hexdigest(),
              'driver_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              'wheel_sha256': OPENBIND.WHEEL_SHA, 'wheel_files_verified': verified,
              'rdkit': rdkit.__version__, 'seed': 42, 'iterations': 1000,
              'force_tolerance': 1e-4, 'rows': rows}
    args.output.write_text(json.dumps(report, indent=2) + '\n', encoding='utf-8')


if __name__ == '__main__':
    main()
