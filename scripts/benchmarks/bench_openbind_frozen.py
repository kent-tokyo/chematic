#!/usr/bin/env python3
"""Run the frozen OpenBind protocol using the shared published-3D scorer."""
import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
import sys
import tempfile
import time
import zipfile

import rdkit
from rdkit import Chem, RDLogger
from rdkit.Chem.Scaffolds import MurckoScaffold

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / 'validation/benchmark_corpora/openbind-2026-12-09'
EXPOSURE = ROOT / 'validation/results/openbind-3d-2026-12-09/exposure.json'
WHEEL_SHA = 'daa004ee585831668d324729d89890edb125b73e8cc26d42aca30f944874c95d'
SPEC = importlib.util.spec_from_file_location('published_3d', ROOT / 'scripts/benchmarks/bench_published_3d_unseen.py')
BENCH = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(BENCH)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def verify_wheel(wheel, site):
    if digest(wheel.read_bytes()) != WHEEL_SHA:
        raise ValueError('published wheel SHA-256 mismatch')
    verified = 0
    with zipfile.ZipFile(wheel) as archive:
        for name in archive.namelist():
            if name.endswith('/') or name.endswith('.dist-info/RECORD'):
                continue
            installed = site / name
            if not installed.is_file() or installed.read_bytes() != archive.read(name):
                raise ValueError(f'installed wheel file mismatch: {name}')
            verified += 1
    return verified


def prepare(mol, source):
    ref = Chem.RemoveHs(mol)
    if not ref.GetNumConformers():
        raise ValueError('reference has no coordinates')
    Chem.AssignStereochemistryFrom3D(ref)
    smiles = Chem.MolToSmiles(ref, canonical=True, isomericSmiles=True)
    mh = Chem.AddHs(Chem.MolFromSmiles(smiles))
    core = MurckoScaffold.GetScaffoldForMol(ref)
    core_map = core_block = None
    if core.GetNumAtoms() >= 3:
        ref_match, mh_match = ref.GetSubstructMatch(core), mh.GetSubstructMatch(core)
        if ref_match and mh_match:
            pos = ref.GetConformer()
            core_map = {str(m): list(pos.GetAtomPosition(r)) for r, m in zip(ref_match, mh_match)}
            core_block = Chem.MolToMolBlock(core)
    return {'source': source, 'smiles': smiles, 'reference': Chem.MolToMolBlock(ref),
            'core': core_map, 'core_block': core_block}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--wheel', required=True, type=Path)
    parser.add_argument('--chematic-site', required=True, type=Path)
    parser.add_argument('--rdkit-site', required=True, type=Path)
    parser.add_argument('--output', required=True, type=Path)
    args = parser.parse_args()
    if rdkit.__version__ != '2025.09.3':
        raise SystemExit('The frozen protocol requires RDKit 2025.09.3')
    RDLogger.DisableLog('rdApp.*')
    verified = verify_wheel(args.wheel, args.chematic_site)
    exposure = json.loads(EXPOSURE.read_text(encoding='utf-8'))
    for entry in exposure['inputs']:
        if digest((SOURCE / entry['name']).read_bytes()) != entry['sha256']:
            raise ValueError('source hash differs from exposure screen')
    lookup = {entry['source']: entry for entry in exposure['rows']}
    results = []
    with tempfile.TemporaryDirectory(prefix='chematic-openbind-') as temp:
        job = Path(temp) / 'job.json'
        for filename in ('xtal-76.sdf', 'xtal-32.sdf'):
            for i, mol in enumerate(Chem.SDMolSupplier(str(SOURCE / filename), removeHs=False)):
                source = f'{filename}#{i}'
                item = lookup[source]
                if item['duplicate_of'] is not None:
                    continue
                entry = {'source': source, 'input_key': item['key'],
                         'tracked_matches': item['matches'], 'arms': {}}
                if mol is None or item['key'] is None:
                    entry['prepare_error'] = 'input was not parsed'
                    results.append(entry)
                    continue
                try:
                    row = prepare(mol, source)
                except (ValueError, RuntimeError) as exc:
                    entry['prepare_error'] = str(exc)
                    results.append(entry)
                    continue
                entry['scored_smiles'] = row['smiles']
                job.write_text(json.dumps({'smiles': row['smiles'], 'confs': 5,
                                           'core': row['core'], 'core_block': row['core_block']}),
                               encoding='utf-8')
                arms = [('chematic-1.3.3', str(args.chematic_site.resolve())),
                        ('rdkit-2025.09.3', str(args.rdkit_site.resolve()))]
                if len(results) % 2:
                    arms.reverse()
                for name, path in arms:
                    kind = 'rdkit' if name.startswith('rdkit') else 'chematic'
                    out = BENCH.run(kind, path, job, 45)
                    res = {k: v for k, v in out.items()
                           if k.endswith('_ns') or k in ('outcome', 'error', 'version', 'wall_s')}
                    if out['outcome'] == 'ok':
                        try:
                            res.update(BENCH.score(row, out))
                        except (ValueError, RuntimeError, OverflowError) as exc:
                            res['scoring_error'] = str(exc)
                    entry['arms'][name] = res
                results.append(entry)
                if len(results) % 10 == 0:
                    print(f'{len(results)} unique records processed', flush=True)
    report = {'protocol_commit': 'e7b206e1', 'wheel_sha256': WHEEL_SHA,
              'wheel_installed_files_verified': verified, 'rdkit': rdkit.__version__,
              'python': sys.version.split()[0], 'created_utc': time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()),
              'scorer_sha256': digest(Path(SPEC.origin).read_bytes()),
              'driver_sha256': digest(Path(__file__).read_bytes()),
              'exposure_sha256': digest(EXPOSURE.read_bytes()),
              'settings': {'conformers': 5, 'seed': 42, 'max_iterations': 200, 'threads_per_arm': 1, 'timeout_seconds': 45},
              'rows': results}
    args.output.write_text(json.dumps(report, indent=2) + '\n', encoding='utf-8')


if __name__ == '__main__':
    main()
