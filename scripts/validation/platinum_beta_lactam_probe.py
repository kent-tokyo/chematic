#!/usr/bin/env python3
"""Compare previously exposed Platinum beta-lactam ring-junction geometries."""
import argparse
import itertools
import json
import math
from pathlib import Path

import chematic
from rdkit import Chem, RDLogger

from etdg_v4_platinum_development import (
    ARCHIVE_HASH, EXPOSURE, SPLIT_HASH, ROOT, check_wheels, indexed_graph_equal, prepare_geometry_checks, score, sha,
)
from etdg_v4_sequential_differential import labels
from selected_sdf_records import selected_records

INDICES = {737, 1566, 1799, 1880, 2251}
# Already consumed during development; this is not a fresh holdout.
EXPOSED_HOLDOUT = {737: '4KR_4KOR_A'}
SPLIT = ROOT / 'validation/results/platinum-diverse-scaffold-split-audited-2026-11-21.json'


def resolve_selection(split_rows, include_exposed_holdout):
    """Do not turn new or changed holdout records into a development sample."""
    split = {row['index']: row for row in split_rows}
    if len(split) != len(split_rows) or not INDICES.issubset(split):
        raise ValueError('audited split missing selected record or contains duplicate indices')
    holdout = {i: split[i]['name'] for i in INDICES if split[i]['split'] == 'holdout'}
    if holdout != EXPOSED_HOLDOUT:
        raise ValueError('holdout selection differs from the known exposure; do not evaluate it')
    selected = INDICES if include_exposed_holdout else INDICES - EXPOSED_HOLDOUT.keys()
    return split, selected


def angle(points, a, b, c):
    u = [x-y for x, y in zip(points[a], points[b])]
    v = [x-y for x, y in zip(points[c], points[b])]
    norm = math.sqrt(sum(x*x for x in u)*sum(x*x for x in v))
    if norm == 0:
        raise ValueError('coincident angle points')
    return math.degrees(math.acos(max(-1., min(1., sum(x*y for x, y in zip(u, v))/norm))))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--archive', type=Path, required=True)
    p.add_argument('--candidate-wheel', type=Path, required=True)
    p.add_argument('--rdkit-wheel', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--relaxed', action='store_true', help='use experimental ring-nitrogen API')
    p.add_argument('--checked-mmff', action='store_true', help='also run checked preembedded MMFF minimization')
    p.add_argument('--include-exposed-holdout', action='store_true', help='reproduce previously exposed holdout record 737')
    args = p.parse_args()
    if sha(args.archive) != ARCHIVE_HASH:
        p.error('archive differs from pinned development input')
    if sha(SPLIT) != SPLIT_HASH:
        p.error('audited split hash mismatch')
    try:
        split, selected = resolve_selection(json.loads(SPLIT.read_text())['rows'], args.include_exposed_holdout)
    except ValueError as error:
        p.error(str(error))
    libraries = check_wheels(args.candidate_wheel, args.rdkit_wheel)
    exposure = json.loads(EXPOSURE.read_text())['molecules']
    RDLogger.DisableLog('rdApp.*')
    rows = []
    for index, ref in selected_records(args.archive, selected):
        if ref is None or ref.GetNumConformers() != 1:
            raise ValueError(f'{index}: missing reference')
        if not ref.HasProp('_Name') or ref.GetProp('_Name') != split[index]['name']:
            raise ValueError(f'{index}: reference name differs from audited split')
        graph = Chem.MolFromSmiles(Chem.MolToSmiles(ref, isomericSmiles=True))
        smiles = Chem.MolToSmiles(graph, isomericSmiles=True)
        if smiles != exposure[index]['smiles']:
            raise ValueError(f'{index}: exposure graph mismatch')
        graph = Chem.MolFromSmiles(smiles)
        if any(a.GetAtomicNum() == 1 or a.GetIsotope() for a in graph.GetAtoms()):
            raise ValueError(f'{index}: unsupported explicit H or isotope')
        mapping = ref.GetSubstructMatch(graph, useChirality=True)
        if len(mapping) != graph.GetNumAtoms() or len(mapping) != ref.GetNumHeavyAtoms():
            raise ValueError(f'{index}: invalid reference mapping')
        ref_graph = Chem.Mol(graph)
        mapped = Chem.Conformer(graph.GetNumAtoms())
        for i, j in enumerate(mapping):
            mapped.SetAtomPosition(i, ref.GetConformer().GetAtomPosition(j))
        ref_graph.AddConformer(mapped)
        mol = Chem.AddHs(graph)
        native = chematic.from_smiles(smiles).add_hydrogens()
        if not indexed_graph_equal(native, mol):
            raise ValueError(f'{index}: indexed graph mismatch')
        rings = graph.GetRingInfo().AtomRings()
        angles = []
        for center in graph.GetAtoms():
            j = center.GetIdx()
            relevant = [r for r in rings if j in r]
            if not (center.GetAtomicNum() == 7 and center.GetDegree() == 3
                    and center.GetHybridization() == Chem.HybridizationType.SP2
                    and len(relevant) >= 2 and any(len(r) == 4 for r in relevant)):
                continue
            for i, k in itertools.combinations([a.GetIdx() for a in center.GetNeighbors()], 2):
                if not any({i, j, k}.issubset(r) for r in relevant):
                    angles.append((i, j, k))
        if len(angles) != 1:
            raise ValueError(f'{index}: expected one unconstrained ring-junction angle, found {angles}')
        triple = angles[0]
        bounds = native.rdkit_bounds_matrix(use_macrocycle_14_config=True)
        i, _, k = triple
        reference = ref_graph.GetConformer().GetPositions().tolist()
        row = {'index': index, 'name': ref.GetProp('_Name'), 'split': split[index]['split'], 'smiles': smiles, 'angle_atoms': triple,
               'reference_angle': angle(reference, *triple),
               'reference_outer_distance': math.dist(reference[i], reference[k]),
               'compatibility_outer_lower': bounds[max(i, k)][min(i, k)], 'compatibility_outer_upper': bounds[min(i, k)][max(i, k)],
               'seeds': {}}
        checks = prepare_geometry_checks(mol)
        for seed in (42, 84, 126, 168):
            try:
                if args.relaxed:
                    coords = native.etkdg_embed_corrected_relaxed_ring_nitrogen(random_seed=seed, et_version=4)
                else:
                    coords = native.etkdg_embed_corrected(random_seed=seed, et_version=4)
                row['seeds'][seed] = {'status': 'ok', 'angle': angle(coords, *triple),
                                       **score(mol, graph, ref_graph, coords, checks, labels(mol))}
                if args.checked_mmff:
                    try:
                        report = native.optimize_embedded_mmff_checked_report([coords], max_mmff_iters=1000)
                        for output in report['conformers']:
                            optimized = output.pop('coordinates')
                            output['angle'] = angle(optimized, *triple)
                            output.update(score(mol, graph, ref_graph, optimized, checks, labels(mol)))
                        row['seeds'][seed]['mmff'] = report
                    except Exception as error:
                        row['seeds'][seed]['mmff_error'] = f'{type(error).__name__}: {error}'

            except Exception as error:
                row['seeds'][seed] = {'status': 'error', 'error': f'{type(error).__name__}: {error}'}
        rows.append(row)
    if {r['index'] for r in rows} != selected:
        raise ValueError('missing input records')
    output = {'archive_sha256': sha(args.archive), 'exposure_sha256': sha(EXPOSURE),
              'split_sha256': sha(SPLIT), 'include_exposed_holdout': args.include_exposed_holdout,
              'record_selector_sha256': sha(ROOT / 'scripts/validation/selected_sdf_records.py'),
              'script_sha256': sha(__file__), 'candidate_wheel_sha256': sha(args.candidate_wheel),
              'rdkit_wheel_sha256': sha(args.rdkit_wheel), 'checked_rdkit_files': libraries, 'relaxed': args.relaxed, 'checked_mmff': args.checked_mmff, 'rows': rows}
    args.output.write_text(json.dumps(output, indent=1, allow_nan=False) + '\n')
    print('records:', len(rows), 'seed failures:', sum(v['status'] != 'ok' for r in rows for v in r['seeds'].values()))


if __name__ == '__main__':
    main()
