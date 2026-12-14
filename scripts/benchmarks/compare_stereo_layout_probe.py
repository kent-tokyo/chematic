#!/usr/bin/env python3
"""Compare final stereo layouts with a three-engine benchmark JSONL baseline.

The baseline is the rows output of layout_2d_quality_three_engines.py. The
candidate is the JSONL output of chematic-mol's stereo_layout_probe example,
run on the same original corpus. The original RDKit atom order is assumed;
this geometric comparison does not verify stereo or establish 2D quality on
other data.
"""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path

from rdkit import Chem, RDLogger, rdBase
import layout_2d_quality_vs_rdkit as quality


def read_rows(path):
    rows = {}
    for line in path.read_text().splitlines():
        row = json.loads(line)
        index = row.get('row')
        if type(index) is not int or index < 0 or index in rows:
            raise ValueError(f'invalid or duplicate row in {path}: {index!r}')
        rows[index] = row
    return rows


def aliases(a, b):
    if a.resolve() == b.resolve():
        return True
    try:
        return os.path.samefile(a, b)
    except FileNotFoundError:
        return False


def score_probe(row_id, row, mol):
    points = row['points']
    if len(points) != mol.GetNumAtoms():
        raise ValueError(f'RDKit atom count mismatch at row {row_id}')
    if row.get('atoms') != [atom.GetAtomicNum() for atom in mol.GetAtoms()]:
        raise ValueError(f'RDKit atom sequence mismatch at row {row_id}')
    if any(not isinstance(p, list) or len(p) != 2 or any(
            type(x) not in (int, float) or not math.isfinite(x) for x in p) for p in points):
        raise ValueError(f'invalid coordinates at row {row_id}')
    bonds = row['bonds']
    if any(not isinstance(b, list) or len(b) != 2 or any(
            type(i) is not int or not 0 <= i < len(points) for i in b) or b[0] == b[1] for b in bonds):
        raise ValueError(f'invalid bond at row {row_id}')
    candidate_edges = {tuple(sorted(b)) for b in bonds}
    rdkit_edges = {tuple(sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))) for b in mol.GetBonds()}
    if len(candidate_edges) != len(bonds) or candidate_edges != rdkit_edges:
        raise ValueError(f'RDKit bond topology mismatch at row {row_id}')
    branch = [a.GetIdx() for a in mol.GetAtoms() if a.GetDegree() == 3 and not a.IsInRing()]
    return quality.score(points, bonds, branch)


def compare(baseline, candidate, baseline_probe=False):
    keys = ('rows', 'old_narrow', 'new_narrow', 'improved', 'worsened',
            'old_clash', 'new_clash', 'old_cross', 'new_cross',
            'clash_worse', 'cross_worse', 'bond_worse')
    if not baseline:
        raise ValueError('baseline is empty')
    counts = dict.fromkeys(keys, 0)
    differences, rdkit_unreadable = [], []
    for row_id, old in sorted(baseline.items()):
        new = candidate.get(row_id)
        if not new or new.get('error') or old.get('smiles') != new.get('smiles'):
            raise ValueError(f'candidate row {row_id} missing, refused, or different')
        mol = Chem.MolFromSmiles(new['smiles'])
        if mol is None:
            if baseline_probe:
                rdkit_unreadable.append(row_id)
                continue
            raise ValueError(f'RDKit cannot parse baseline row {row_id}')
        if baseline_probe:
            if old.get('error'):
                raise ValueError(f'baseline probe refused row {row_id}')
            before = score_probe(row_id, old, mol)
        else:
            before = old['chematic']
        after = score_probe(row_id, new, mol)
        counts['rows'] += 1
        counts['old_narrow'] += before['narrow_branches'] > 0
        counts['new_narrow'] += after['narrow_branches'] > 0
        counts['improved'] += after['narrow_branches'] < before['narrow_branches']
        counts['worsened'] += after['narrow_branches'] > before['narrow_branches']
        for label, key in (('clash', 'clashes'), ('cross', 'crossings')):
            counts['old_' + label] += before[key] > 0
            counts['new_' + label] += after[key] > 0
            counts[label + '_worse'] += after[key] > before[key]
        counts['bond_worse'] += after['bond_dev'] > 0.2 and before['bond_dev'] <= 0.2
        if (after['narrow_branches'] != before['narrow_branches']
                or after['clashes'] > before['clashes'] or after['crossings'] > before['crossings']):
            differences.append({'row': row_id, 'smiles': new['smiles'], 'before': before, 'after': after})
    if counts['rows'] == 0:
        raise ValueError('no comparable rows')
    return {'counts': counts, 'candidate_extra_rows': len(candidate.keys() - baseline.keys()),
            'rdkit_unreadable': rdkit_unreadable, 'differences': differences}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--baseline', required=True, type=Path)
    parser.add_argument('--candidate', required=True, type=Path)
    parser.add_argument('--baseline-probe', action='store_true', help='baseline is raw probe JSONL, not scored three-engine rows')
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    if args.output and any(aliases(args.output, source) for source in (args.baseline, args.candidate)):
        parser.error('output must not alias an input')
    RDLogger.DisableLog('rdApp.*')
    try:
        result = compare(read_rows(args.baseline), read_rows(args.candidate), args.baseline_probe)
        result.update({'rdkit': rdBase.rdkitVersion,
                       'baseline_sha256': hashlib.sha256(args.baseline.read_bytes()).hexdigest(),
                       'candidate_sha256': hashlib.sha256(args.candidate.read_bytes()).hexdigest(),
                       'stereochemistry_verified': False})
        text = json.dumps(result, indent=2, allow_nan=False) + '\n'
        if args.output:
            args.output.write_text(text)
        print(json.dumps(result['counts'], indent=2))
    except (OSError, ValueError, KeyError, TypeError, IndexError) as error:
        parser.error(str(error))


if __name__ == '__main__':
    main()
