#!/usr/bin/env python3
"""Post-hoc same-start three-version MMFF minimization diagnostic.

One initial RDKit 2025 conformer per OpenBind molecule is supplied unchanged
by atom index to chematic 1.3.3 and both pinned RDKit versions. The same RDKit
2025 MMFF94 scorer evaluates every optimized structure. The related, exposed
molecules are diagnostic and do not establish an independent holdout.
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
import zipfile

import rdkit
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

ROOT = Path(__file__).resolve().parents[2]
BASELINE = ROOT / 'validation/results/openbind-3d-2026-12-09/results.json'
SPEC = importlib.util.spec_from_file_location('stopping', ROOT / 'scripts/benchmarks/probe_openbind_stopping.py')
STOPPING = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(STOPPING)
WHEEL_2025 = 'b3fae0bb33296426c33d7094bd5cd1bb754047c6ace0461c182457f8e5e48b4b'
WHEEL_2026 = 'e16c467cb254a223e59a0cf81358c6b39da15a99d2909170d693e95778fddb41'
RDKIT_CHILD = '''import json,sys,rdkit
from rdkit import Chem,RDLogger
from rdkit.Chem import AllChem
RDLogger.DisableLog('rdApp.*')
j=json.load(sys.stdin); m=Chem.AddHs(Chem.MolFromSmiles(j['smiles']))
if m.GetNumAtoms()!=len(j['coords']): raise ValueError('atom count mismatch')
c=Chem.Conformer(m.GetNumAtoms())
for i,p in enumerate(j['coords']): c.SetAtomPosition(i,p)
m.AddConformer(c)
props=AllChem.MMFFGetMoleculeProperties(m,mmffVariant='MMFF94')
ff=AllChem.MMFFGetMoleculeForceField(m,props)
status=ff.Minimize(maxIts=1000)
print(json.dumps({'version':rdkit.__version__, 'status':status, 'energy':ff.CalcEnergy(),
                  'coords':[list(m.GetConformer().GetAtomPosition(i)) for i in range(m.GetNumAtoms())]}))
'''


def sha(data):
    return hashlib.sha256(data).hexdigest()


def verify_wheel(wheel, site, expected):
    if sha(wheel.read_bytes()) != expected:
        raise ValueError(f'wheel hash mismatch: {wheel}')
    count = 0
    with zipfile.ZipFile(wheel) as archive:
        for name in archive.namelist():
            if name.endswith('/') or name.endswith('.dist-info/RECORD'):
                continue
            installed = site / name
            if not installed.is_file() or installed.read_bytes() != archive.read(name):
                raise ValueError(f'installed file mismatch: {installed}')
            count += 1
    return count


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--chematic-wheel', type=Path, required=True)
    ap.add_argument('--chematic-site', type=Path, required=True)
    ap.add_argument('--rdkit-2025-wheel', type=Path, required=True)
    ap.add_argument('--rdkit-2025-site', type=Path, required=True)
    ap.add_argument('--rdkit-2026-wheel', type=Path, required=True)
    ap.add_argument('--rdkit-2026-site', type=Path, required=True)
    ap.add_argument('--output', type=Path, required=True)
    args = ap.parse_args()
    if rdkit.__version__ != '2025.09.3' or not Path(rdkit.__file__).resolve().is_relative_to(args.rdkit_2025_site.resolve()):
        raise ValueError('parent must load RDKit 2025.09.3 from --rdkit-2025-site')
    verified = {
        'chematic': STOPPING.OPENBIND.verify_wheel(args.chematic_wheel, args.chematic_site),
        'rdkit-2025': verify_wheel(args.rdkit_2025_wheel, args.rdkit_2025_site, WHEEL_2025),
        'rdkit-2026': verify_wheel(args.rdkit_2026_wheel, args.rdkit_2026_site, WHEEL_2026),
    }
    RDLogger.DisableLog('rdApp.*')
    raw = BASELINE.read_bytes()
    baseline = json.loads(raw)
    if baseline['protocol_commit'] != 'e7b206e1' or len(baseline['rows']) != 76:
        raise ValueError('unexpected baseline')
    rows = []
    for row in baseline['rows']:
        smiles = row['scored_smiles']
        mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
        params = AllChem.ETKDGv3()
        params.randomSeed = 42
        params.numThreads = 1
        if AllChem.EmbedMolecule(mol, params) != 0:
            raise ValueError(f"embedding failed: {row['source']}")
        initial = [list(mol.GetConformer().GetAtomPosition(i)) for i in range(mol.GetNumAtoms())]
        props = AllChem.MMFFGetMoleculeProperties(mol, mmffVariant='MMFF94')
        if props is None:
            raise ValueError('MMFF94 parameters missing')
        arms = [('chematic-1.3.3', args.chematic_site, STOPPING.CHILD),
                ('rdkit-2025.09.3', args.rdkit_2025_site, RDKIT_CHILD),
                ('rdkit-2026.03.6', args.rdkit_2026_site, RDKIT_CHILD)]
        item = {'source': row['source'], 'arms': {}}
        if len(rows) % 2:
            arms.reverse()
        for name, site, child in arms:
            env = dict(os.environ, PYTHONPATH=str(site.resolve()), RAYON_NUM_THREADS='1')
            process = subprocess.run([sys.executable, '-s', '-c', child],
                                     input=json.dumps({'smiles': smiles, 'coords': initial}),
                                     capture_output=True, text=True, check=True, timeout=45, env=env)
            output = json.loads(process.stdout)
            if output['version'] != name.split('-', 1)[1] or len(output['coords']) != mol.GetNumAtoms():
                raise ValueError(f'{name}: unexpected version or atom count')
            for i, coord in enumerate(output['coords']):
                if len(coord) != 3 or not all(math.isfinite(x) for x in coord):
                    raise ValueError('non-finite or invalid coordinates')
                mol.GetConformer().SetAtomPosition(i, coord)
            score = STOPPING.score(mol, props)
            item['arms'][name] = {'status': output['status'], **score,
                                  'optimizer_reported_energy_kcal_mol': output['energy']}
        rows.append(item)
        if len(rows) % 10 == 0:
            print(f'{len(rows)}/76 molecules', flush=True)
    report = {'scope': 'post-hoc, one shared initial conformer on each of 76 exposed related molecules',
              'baseline_sha256': sha(raw), 'driver_sha256': sha(Path(__file__).read_bytes()),
              'shared_scorer_sha256': sha(Path(STOPPING.__file__).read_bytes()),
              'wheel_sha256': {'chematic': STOPPING.OPENBIND.WHEEL_SHA,
                               'rdkit-2025': WHEEL_2025, 'rdkit-2026': WHEEL_2026},
              'installed_files_verified': verified, 'seed': 42, 'iterations': 1000,
              'rows': rows}
    args.output.write_text(json.dumps(report, indent=2) + '\n', encoding='utf-8')


if __name__ == '__main__':
    main()
