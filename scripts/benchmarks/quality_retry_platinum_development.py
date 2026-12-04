#!/usr/bin/env python3
"""Compare quality-profile retry against RDKit on mirrored Platinum development poses."""
import argparse
import gzip
import hashlib
import json
import os
import platform
import sys
import time
from pathlib import Path

import chematic
import chematic.chematic as extension
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import AllChem
from platinum_development_probe import graph_matches, rms_values, stereo_violations
from platinum_geometry import prepare_geometry_checks, check_geometry

ROOT = Path(__file__).resolve().parents[2]
SPLIT = ROOT / 'validation/results/platinum-diverse-scaffold-split-strict-2026-11-21.json'
MANIFEST = ROOT / 'validation/manifests/platinum-diverse-2017-exposure.json'
MIRROR_SHA256 = '8f3a242e76c996f8193de28a37b31319a36e3d58ef32e45130fcb8fb8cbc3a77'


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()



def reference_without_explicit_hydrogens(mol):
    # This mirror marks atom valences explicitly. Remove hydrogens while
    # retaining the heavy-atom coordinates, then re-enable implicit valence
    # on their neighbours. The indexed manifest comparison below rejects any
    # graph or stereochemistry changed by this conversion.
    edited = Chem.RWMol(mol)
    neighbors = {a.GetNeighbors()[0].GetIdx() for a in mol.GetAtoms()
                 if a.GetAtomicNum() == 1 and a.GetDegree() == 1}
    for atom in edited.GetAtoms():
        if atom.GetIdx() in neighbors:
            hydrogen_count = sum(n.GetAtomicNum() == 1 for n in atom.GetNeighbors())
            if atom.GetAtomicNum() == 7 and atom.GetIsAromatic():
                atom.SetNumExplicitHs(atom.GetNumExplicitHs() + hydrogen_count)
                atom.SetNoImplicit(True)
            else:
                atom.SetNoImplicit(False)
    for index in reversed(range(mol.GetNumAtoms())):
        if mol.GetAtomWithIdx(index).GetAtomicNum() == 1:
            edited.RemoveAtom(index)
    heavy = edited.GetMol()
    Chem.SanitizeMol(heavy)
    return heavy


def metrics(mol, reference, coords, statuses, energies):
    checks = prepare_geometry_checks(mol)
    return {'count': len(coords), 'statuses': statuses, 'energies': energies,
            'rmsd': rms_values(mol, reference, coords),
            'stereo': stereo_violations(mol, coords),
            'geometry': [check_geometry(c, checks) for c in coords]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--sdf-gz', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--limit', type=int, default=20)
    args = parser.parse_args()
    if args.limit < 1 or digest(args.sdf_gz) != MIRROR_SHA256:
        parser.error('limit must be positive and mirror archive must match pinned SHA-256')
    RDLogger.DisableLog('rdApp.*')
    split = json.loads(SPLIT.read_text())
    manifest = json.loads(MANIFEST.read_text())
    if manifest['source_sha256'] != split['source_sha256']:
        parser.error('manifest and split source differ')
    eligible = sorted((r for r in split['rows'] if r.get('split') == 'development'),
                      key=lambda r: hashlib.sha256(r['name'].encode()).digest())[:args.limit]
    selected = {r['index']: r for r in eligible}
    result = {'scope': 'pinned mirrored Platinum development records; four requested results',
              'mirror_archive_sha256': digest(args.sdf_gz), 'split_sha256': digest(SPLIT),
              'original_split_source_sha256': split['source_sha256'],
              'manifest_sha256': digest(MANIFEST), 'script_sha256': digest(__file__),
              'extension_sha256': digest(extension.__file__), 'rdkit': rdBase.rdkitVersion,
              'python': sys.version.split()[0], 'platform': platform.platform(),
              'rayon_num_threads': os.getenv('RAYON_NUM_THREADS'), 'seed': 42,
              'requested': 4, 'initial_iters': 200, 'retry_iters': 400, 'retry_candidates': 4,
              'selection': 'development partition sorted by SHA256(name)', 'rows': []}
    with gzip.open(args.sdf_gz, 'rb') as stream:
        supplier = Chem.ForwardSDMolSupplier(stream, removeHs=False)
        for index, ref in enumerate(supplier):
            if index not in selected:
                continue
            entry = selected[index]
            row = {'index': index, 'name': entry['name']}
            try:
                if ref is None or ref.GetProp('_Name') != entry['name']:
                    raise ValueError('mirror name or index mismatch')
                heavy = reference_without_explicit_hydrogens(ref)
                smiles = Chem.MolToSmiles(heavy, isomericSmiles=True)
                graph = Chem.MolFromSmiles(smiles)
                if graph is None or len(Chem.GetMolFrags(graph)) != 1:
                    raise ValueError('invalid or multifragment')
                expected = Chem.MolFromSmiles(manifest['molecules'][index]['smiles'])
                if expected is None or Chem.MolToSmiles(expected, isomericSmiles=True) != smiles:
                    raise ValueError('mirror graph differs from indexed exposure manifest')
                mol = Chem.AddHs(graph)
                if not AllChem.MMFFHasAllMoleculeParams(mol):
                    raise ValueError('RDKit MMFF parameters unavailable')
                other = chematic.from_smiles(smiles).add_hydrogens()
                if not graph_matches(other, mol):
                    raise ValueError('indexed graph mismatch')
                row.update(status='ok', smiles=smiles)
                for arm, kwargs in [('quality', {}), ('quality_retry', {'retry_max_iters': 400, 'retry_candidates': 4})]:
                    start = time.perf_counter()
                    conformers = other.etkdg_embed_multiple_confs_mmff_best_gradient(4, random_seed=42, max_mmff_iters=200, **kwargs)
                    elapsed = time.perf_counter() - start
                    data = metrics(mol, heavy, [c[2] for c in conformers], [c[0] for c in conformers], [c[1] for c in conformers])
                    data['seconds'] = elapsed
                    row[arm] = data
                rdmol = Chem.Mol(mol)
                params = AllChem.ETKDGv3()
                params.randomSeed = 42
                params.numThreads = 1
                start = time.perf_counter()
                ids = list(AllChem.EmbedMultipleConfs(rdmol, numConfs=4, params=params))
                optimized = AllChem.MMFFOptimizeMoleculeConfs(rdmol, numThreads=1, maxIters=200) if ids else []
                elapsed = time.perf_counter() - start
                coords = [[list(rdmol.GetConformer(cid).GetAtomPosition(i)) for i in range(rdmol.GetNumAtoms())] for cid in ids]
                data = metrics(mol, heavy, coords, [r[0] for r in optimized], [r[1] for r in optimized])
                data['seconds'] = elapsed
                row['rdkit'] = data
            except Exception as exc:
                row['status'] = 'error'
                row['error'] = f'{type(exc).__name__}: {exc}'
            result['rows'].append(row)
            args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + '\n')
            print(index, row['name'], row['status'], flush=True)
    if len(result['rows']) != len(selected):
        raise RuntimeError('mirror is missing selected records')


if __name__ == '__main__':
    main()
