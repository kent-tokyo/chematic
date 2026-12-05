#!/usr/bin/env python3
"""Compare experimental ring-nitrogen embeddings on a fixed exposed corpus."""
import argparse
import hashlib
import json
import random
import platform
import sys
from pathlib import Path

import chematic
from rdkit import Chem, RDLogger, rdBase

from etdg_v4_platinum_development import check_wheels, indexed_graph_equal, sha
from etdg_v4_sequential_differential import CORPUS, inferred, labels, stereo
from platinum_geometry import check_geometry, prepare_geometry_checks


def candidate_centers(mol):
    rings = mol.GetRingInfo().AtomRings()
    return [a.GetIdx() for a in mol.GetAtoms()
            if a.GetAtomicNum() == 7 and a.GetHybridization() == Chem.HybridizationType.SP2
            and a.GetDegree() == 3 and sum(a.GetIdx() in r for r in rings) >= 2
            and any(len(r) == 4 and a.GetIdx() in r for r in rings)]


def beta_lactam_centers(mol):
    rings = mol.GetRingInfo().AtomRings()
    out = []
    for i in candidate_centers(mol):
        atom = mol.GetAtomWithIdx(i)
        if atom.GetFormalCharge() != 0 or atom.GetIsAromatic() or any(
                b.GetBondType() != Chem.BondType.SINGLE for b in atom.GetBonds()):
            continue
        for ring in (r for r in rings if len(r) == 4 and i in r):
            if any(n.GetIdx() in ring and n.GetAtomicNum() == 6 and any(
                    b.GetBondType() == Chem.BondType.DOUBLE and b.GetOtherAtom(n).GetAtomicNum() == 8
                    for b in n.GetBonds()) for n in atom.GetNeighbors()):
                out.append(i)
                break
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--candidate-wheel', type=Path, required=True)
    p.add_argument('--rdkit-wheel', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    a = p.parse_args()
    checked = check_wheels(a.candidate_wheel, a.rdkit_wheel)
    RDLogger.DisableLog('rdApp.*')
    source = [line.split()[0] for line in CORPUS.read_text().splitlines() if line.strip()]
    if len(source) != 10000:
        raise ValueError('unexpected corpus size')
    classified = []
    for index, smiles in enumerate(source):
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            raise ValueError(f'cannot classify corpus row {index}')
        centers = candidate_centers(mol)
        classified.append((index, smiles, centers))
    hits = [r for r in classified if r[2]]
    controls = random.Random(20261205).sample([r for r in classified if not r[2]], 250)
    selected = sorted(hits + controls)
    result = {'corpus_sha256': sha(CORPUS), 'script_sha256': sha(__file__),
              'geometry_sha256': sha(Path('scripts/benchmarks/platinum_geometry.py')),
              'stereo_sha256': sha(Path('scripts/validation/etdg_v4_sequential_differential.py')),
              'candidate_wheel_sha256': sha(a.candidate_wheel), 'rdkit_wheel_sha256': sha(a.rdkit_wheel),
              'checked_rdkit_files': checked, 'rdkit': rdBase.rdkitVersion, 'platform': platform.platform(), 'python': sys.version,
              'selection': {'candidate_centers': len(hits), 'controls': 250,
                            'control_seed': 20261205, 'max_explicit_atoms': 100,
                            'hit_seeds': [42, 84, 126, 168], 'control_seeds': [42]}, 'rows': []}
    for index, smiles, centers in selected:
        row = {'index': index, 'smiles': smiles, 'candidate_centers': centers}
        try:
            graph = Chem.MolFromSmiles(smiles)
            if len(Chem.GetMolFrags(graph)) != 1:
                raise ValueError('multiple fragments')
            if any(x.GetIsotope() for x in graph.GetAtoms()):
                raise ValueError('isotope graph identity not checked')
            canonical = Chem.MolToSmiles(graph, isomericSmiles=True)
            graph = Chem.MolFromSmiles(canonical)
            row['canonical_smiles'] = canonical
            row['beta_lactam_centers'] = beta_lactam_centers(graph)
            mol = Chem.AddHs(graph)
            if mol.GetNumAtoms() > 100:
                raise ValueError('more than 100 explicit atoms')
            native = chematic.from_smiles(canonical).add_hydrogens()
            if not indexed_graph_equal(native, mol):
                raise ValueError('indexed graph mismatch')
            converted = Chem.MolFromSmiles(native.rdkit_smiles)
            if converted is None or Chem.MolToSmiles(Chem.RemoveHs(converted), isomericSmiles=True) != Chem.MolToSmiles(graph, isomericSmiles=True):
                raise ValueError('stereochemical graph mismatch')
            expected = labels(mol)
            checks = prepare_geometry_checks(mol)
            row.update(atoms=mol.GetNumAtoms(), expected_stereo=expected,
                       geometry_coverage={'bonds': len(checks[0]), 'bond_total': mol.GetNumBonds(),
                           'angles': len(checks[1]), 'angle_total': sum(x.GetDegree() * (x.GetDegree()-1)//2 for x in mol.GetAtoms())}, attempts=[])
            for seed in ([42, 84, 126, 168] if centers else [42]):
                attempt = {'seed': seed}
                coords_by_arm = {}
                for arm in ('corrected', 'relaxed'):
                    try:
                        fn = native.etkdg_embed_corrected if arm == 'corrected' else native.etkdg_embed_corrected_relaxed_ring_nitrogen
                        coords = fn(random_seed=seed, et_version=4)
                        if len(coords) != mol.GetNumAtoms():
                            raise ValueError('coordinate count mismatch')
                        coords_by_arm[arm] = coords
                        attempt[arm] = {'status': 'ok', 'geometry': check_geometry(coords, checks),
                                        'stereo': stereo(expected, inferred(mol, coords))}
                    except Exception as error:
                        attempt[arm] = {'status': 'error', 'error': f'{type(error).__name__}: {error}'}
                if len(coords_by_arm) == 2:
                    attempt['identical_coordinates'] = coords_by_arm['corrected'] == coords_by_arm['relaxed']
                row['attempts'].append(attempt)
        except Exception as error:
            row['excluded'] = f'{type(error).__name__}: {error}'
        result['rows'].append(row)
    a.output.write_text(json.dumps(result, indent=1, allow_nan=False) + '\n')
    print('hits', len(hits), 'controls', len(controls), 'excluded', sum('excluded' in r for r in result['rows']))


if __name__ == '__main__':
    main()
