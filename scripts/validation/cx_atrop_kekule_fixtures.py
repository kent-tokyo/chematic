#!/usr/bin/env python3
"""Generate exposed CX wedge-sign fixtures against RDKit 2026.09.3."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import random

import chematic
from rdkit import Chem, RDLogger, rdBase

CORPUS_SHA = 'f48777e96f74738336f47f682fbff5af6775a3474fe25daa28b595340feee95f'


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def axis_reference(cx):
    mol = Chem.MolFromSmiles(cx)
    if mol is None:
        return None
    return sorted([min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()),
                   max(b.GetBeginAtomIdx(), b.GetEndAtomIdx()),
                   'CW' if b.GetStereo() == Chem.BondStereo.STEREOATROPCW else 'CCW']
                  for b in mol.GetBonds() if b.GetStereo() in (
                      Chem.BondStereo.STEREOATROPCW, Chem.BondStereo.STEREOATROPCCW))


def cx_for(base, pairs, mask):
    fields = []
    for up in (True, False):
        values = [f'{atom}.{bond}' for i, (atom, bond) in enumerate(pairs)
                  if bool(mask & (1 << i)) == up]
        if values:
            fields.append(('wU:' if up else 'wD:') + ','.join(values))
    return base + ' |' + ','.join(fields) + '|'


def write(path, payload):
    raw = (json.dumps(payload, sort_keys=True, separators=(',', ':')) + '\n').encode()
    path.write_bytes(gzip.compress(raw, compresslevel=9, mtime=0))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('corpus', type=Path)
    parser.add_argument('output_dir', type=Path)
    args = parser.parse_args()
    if sha(args.corpus) != CORPUS_SHA or rdBase.rdkitVersion != '2026.09.3':
        parser.error('unexpected corpus or RDKit release')
    RDLogger.DisableLog('rdApp.*')
    rng = random.Random(20261207)
    selected = []
    for index, line in enumerate(args.corpus.read_text().splitlines()):
        smiles = line.split()[0]
        ref = Chem.MolFromSmiles(smiles)
        if ref is None or any(a.GetAtomicNum() == 1 for a in ref.GetAtoms()):
            continue
        axes = [b for b in ref.GetBonds() if b.GetBondType() == Chem.BondType.SINGLE
                and not b.IsInRing() and b.GetBeginAtom().GetIsAromatic()
                and b.GetEndAtom().GetIsAromatic()]
        if not axes:
            continue
        try:
            candidate = chematic.from_smiles(smiles)
        except ValueError:
            continue
        if [a.GetAtomicNum() for a in ref.GetAtoms()] != [a[1] for a in candidate.atom_table]:
            continue
        bonds = candidate.bond_table
        lookup = {tuple(sorted((b[0], b[1]))): i for i, b in enumerate(bonds)}
        if len(lookup) != ref.GetNumBonds():
            continue
        axis = rng.choice(axes)
        slots = []
        for atom in (axis.GetBeginAtom(), axis.GetEndAtom()):
            for bond in atom.GetBonds():
                if bond.GetIdx() == axis.GetIdx():
                    continue
                endpoints = tuple(sorted((bond.GetBeginAtomIdx(), bond.GetEndAtomIdx())))
                if endpoints in lookup:
                    slots.append((atom.GetIdx(), lookup[endpoints]))
        if len(slots) < 3:
            continue
        rng.shuffle(slots)
        pairs, seen = [], set()
        for atom, bond in slots:
            if bond not in seen:
                pairs.append((atom, bond))
                seen.add(bond)
            if len(pairs) == 3:
                break
        if len(pairs) != 3:
            continue
        # Consume one sign per selected wedge, matching the original exploratory draw.
        original_signs = [rng.choice((True, False)) for _ in pairs]
        mask = sum(1 << i for i, value in enumerate(original_signs) if value)
        cx = cx_for(smiles, pairs, mask)
        parsed = Chem.MolFromSmiles(cx)
        if parsed is None:
            continue
        ref_graph = sorted(tuple(sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))) for b in parsed.GetBonds())
        if ref_graph != sorted(lookup):
            continue
        selected.append({'i': index, 'smiles': smiles, 'pairs': pairs})
        if len(selected) == 1000:
            break
    if len(selected) != 897:
        parser.error(f'unexpected selected count: {len(selected)}')
    arbitrary_rng = random.Random(20261208)
    all_rng = random.Random(20261209)
    adjacent, arbitrary, all_bonds = [], [], []
    for item in selected:
        smiles = item['smiles']
        mol = chematic.from_smiles(smiles)
        valid = [(i, b) for i, b in enumerate(mol.bond_table) if b[2] in ('SINGLE', 'AROMATIC')]
        if len(valid) < 3:
            parser.error('arbitrary fixture needs three bonds')
        picked = arbitrary_rng.sample(valid, 3)
        random_pairs = [(arbitrary_rng.choice((bond[0], bond[1])), i) for i, bond in picked]
        all_picked = all_rng.sample(list(enumerate(mol.bond_table)), 3)
        all_pairs = [(all_rng.choice((bond[0], bond[1])), i) for i, bond in all_picked]
        for dest, pairs in ((adjacent, item['pairs']), (arbitrary, random_pairs), (all_bonds, all_pairs)):
            for mask in range(8):
                cx = cx_for(smiles, pairs, mask)
                axes = axis_reference(cx)
                if axes is None:
                    parser.error(f'RDKit rejected generated case {item["i"]}:{mask}')
                dest.append({'i': f'{item["i"]}:{mask}', 'cx': cx, 'expected': axes})
    meta = {'corpus_sha256': CORPUS_SHA, 'rdkit': rdBase.rdkitVersion,
            'rdkit_extension_sha256': sha(rdBase.__file__),
            'chematic_extension_sha256': sha(chematic.chematic.__file__),
            'script_sha256': sha(__file__), 'rng_seeds': [20261207, 20261208, 20261209],
            'molecules': len(selected)}
    args.output_dir.mkdir(parents=True, exist_ok=True)
    for label, rows in (('adjacent', adjacent), ('arbitrary', arbitrary), ('all-bonds', all_bonds)):
        write(args.output_dir / f'{label}-fixture.json.gz', {'metadata': meta, 'rows': rows})
        print(label, 'rows', len(rows), 'rdkit_axes', sum(len(r['expected']) for r in rows))


if __name__ == '__main__':
    main()
