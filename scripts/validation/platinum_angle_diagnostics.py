#!/usr/bin/env python3
"""Investigate angle flags on the exposed Platinum development sample.

This is a targeted follow-up, not a held-out conformer-quality estimate.
"""
import argparse
import gzip
import json
import math
from pathlib import Path

import chematic
import rdkit
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import AllChem

from etdg_v4_platinum_development import (
    ARCHIVE_HASH, SPLIT_HASH, check_wheels, indexed_graph_equal,
    prepare_geometry_checks, score, sha,
)
from etdg_v4_sequential_differential import labels


def violations(mol, coords, angles, mapping=None, reference=None):
    result = []
    for i, j, k, target in angles:
        def value(a, b, c):
            u = [a[n] - b[n] for n in range(3)]
            v = [c[n] - b[n] for n in range(3)]
            norm = math.sqrt(sum(x*x for x in u) * sum(x*x for x in v))
            if norm == 0:
                return None
            return math.degrees(math.acos(max(-1., min(1., sum(x*y for x, y in zip(u, v)) / norm))))
        actual = value(coords[i], coords[j], coords[k])
        if actual is not None and abs(actual - target) <= 35:
            continue
        observed = None
        if mapping is not None and max(i, j, k) < len(mapping):
            observed = value(*(reference[mapping[t]] for t in (i, j, k)))
        center = mol.GetAtomWithIdx(j)
        result.append({'atoms': [i, j, k],
                       'elements': [mol.GetAtomWithIdx(t).GetSymbol() for t in (i, j, k)],
                       'center_hybridization': str(center.GetHybridization()),
                       'center_in_ring': center.IsInRing(),
                       'degrees': actual, 'uff_reference_degrees': target,
                       'experimental_degrees': observed})
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--archive', type=Path, required=True)
    p.add_argument('--split', type=Path, required=True)
    p.add_argument('--baseline', type=Path, required=True)
    p.add_argument('--candidate-wheel', type=Path, required=True)
    p.add_argument('--rdkit-wheel', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    args = p.parse_args()
    if sha(args.archive) != ARCHIVE_HASH or sha(args.split) != SPLIT_HASH:
        p.error('archive or split hash mismatch')
    checked = check_wheels(args.candidate_wheel, args.rdkit_wheel)
    baseline = json.loads(args.baseline.read_text())
    if (baseline['archive_sha256'] != sha(args.archive) or baseline['split_sha256'] != sha(args.split)
            or baseline['candidate_wheel_sha256'] != sha(args.candidate_wheel)
            or baseline['rdkit_wheel_sha256'] != sha(args.rdkit_wheel)):
        p.error('baseline inputs or wheel identity mismatch')
    selected = {r['index']: r for r in baseline['rows'] if r.get('checked', {}).get('status') == 'ok'
                and r['checked']['geometry']['angle_violations'] > 0}
    RDLogger.DisableLog('rdApp.*')
    rows = []
    with gzip.open(args.archive, 'rb') as stream:
        for index, reference in enumerate(Chem.ForwardSDMolSupplier(stream, removeHs=False)):
            if index not in selected:
                continue
            item = selected[index]
            if reference is None or reference.GetProp('_Name') != item['name']:
                raise ValueError(f'{index}: reference identity differs')
            graph = Chem.MolFromSmiles(item['smiles'])
            mapping = reference.GetSubstructMatch(graph, useChirality=True)
            if len(mapping) != graph.GetNumAtoms() or len(mapping) != reference.GetNumHeavyAtoms():
                raise ValueError(f'{index}: incomplete reference mapping')
            ref = Chem.Mol(graph)
            conf = Chem.Conformer(graph.GetNumAtoms())
            for j, src in enumerate(mapping):
                conf.SetAtomPosition(j, reference.GetConformer().GetAtomPosition(src))
            ref.AddConformer(conf)
            mol = Chem.AddHs(graph)
            native = chematic.from_smiles(item['smiles']).add_hydrogens()
            if not indexed_graph_equal(native, mol):
                raise ValueError(f'{index}: indexed graph mismatch')
            checks = prepare_geometry_checks(mol)
            expected = labels(mol)
            refpos = reference.GetConformer().GetPositions().tolist()
            out = {'index': index, 'name': item['name'], 'smiles': item['smiles'], 'arms': {}}
            for seed in (42, 84, 126, 168):
                coords = native.etkdg_embed_corrected(random_seed=seed, et_version=4)
                if coords is None:
                    out['arms'][f'corrected_{seed}'] = {'status': 'failed'}
                    continue
                result = score(mol, graph, ref, coords, checks, expected)
                result['angles'] = violations(mol, coords, checks[1], mapping, refpos)
                out['arms'][f'corrected_{seed}'] = {'status': 'ok', **result}
            # Apply both minimizers to the same corrected seed-42 coordinates.
            original = native.etkdg_embed_corrected(random_seed=42, et_version=4)
            try:
                ff = native.mmff_force_field(original)
                before = ff.energy()
                status, energy = ff.minimize_(max_iters=1000)
                coords = ff.positions
                result = score(mol, graph, ref, coords, checks, expected)
                result['angles'] = violations(mol, coords, checks[1], mapping, refpos)
                out['arms']['chematic_mmff'] = {'status': 'ok', 'minimizer_status': status,
                                                  'energy_before': before, 'energy_after': energy, **result}
            except Exception as error:
                out['arms']['chematic_mmff'] = {'status': 'error', 'error': f'{type(error).__name__}: {error}'}
            try:
                mmff_mol = Chem.Mol(mol)
                initial = Chem.Conformer(mol.GetNumAtoms())
                initial.Set3D(True)
                for atom, xyz in enumerate(original):
                    initial.SetAtomPosition(atom, xyz)
                mmff_mol.AddConformer(initial)
                props = AllChem.MMFFGetMoleculeProperties(mmff_mol)
                if props is None:
                    raise ValueError('MMFF parameters unavailable')
                ff = AllChem.MMFFGetMoleculeForceField(mmff_mol, props)
                before = ff.CalcEnergy()
                status = ff.Minimize(maxIts=1000)
                energy = ff.CalcEnergy()
                coords = mmff_mol.GetConformer().GetPositions().tolist()
                result = score(mol, graph, ref, coords, checks, expected)
                result['angles'] = violations(mol, coords, checks[1], mapping, refpos)
                out['arms']['rdkit_mmff'] = {'status': 'ok', 'minimizer_status': status,
                                               'energy_before': before, 'energy_after': energy, **result}
            except Exception as error:
                out['arms']['rdkit_mmff'] = {'status': 'error', 'error': f'{type(error).__name__}: {error}'}
            candidate = Chem.Mol(mol)
            params = AllChem.ETKDGv3()
            params.ETversion, params.randomSeed, params.numThreads = 4, 42, 1
            params.useLegacyImplementation = True
            if AllChem.EmbedMolecule(candidate, params) != 0:
                out['arms']['rdkit_42'] = {'status': 'failed'}
            else:
                coords = candidate.GetConformer().GetPositions().tolist()
                result = score(mol, graph, ref, coords, checks, expected)
                result['angles'] = violations(mol, coords, checks[1], mapping, refpos)
                out['arms']['rdkit_42'] = {'status': 'ok', **result}
            if out['arms']['corrected_42']['geometry'] != item['checked']['geometry']:
                raise ValueError(f'{index}: baseline geometry not reproduced')
            rows.append(out)
    if len(rows) != len(selected):
        raise ValueError('not all selected records found')
    output = {'baseline_sha256': sha(args.baseline), 'archive_sha256': sha(args.archive),
              'split_sha256': sha(args.split), 'candidate_wheel_sha256': sha(args.candidate_wheel),
              'rdkit_wheel_sha256': sha(args.rdkit_wheel), 'rdkit': rdBase.rdkitVersion,
              'checked_rdkit_files': checked, 'script_sha256': sha(__file__), 'rows': rows}
    args.output.write_text(json.dumps(output, indent=1, allow_nan=False) + '\n')
    print('selected:', len(rows), 'alternate seeds:', (84, 126, 168))


if __name__ == '__main__':
    main()
