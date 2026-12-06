#!/usr/bin/env python3
"""Classify published-WASM MOL2 round trips using RDKit; flags can overlap."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path

from rdkit import Chem, RDLogger, rdBase


def marked_atoms(mol):
    return {atom.GetIdx() for atom in mol.GetAtoms()
            if atom.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED}


def stereo_bond_count(mol):
    configured = (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ,
                  Chem.BondStereo.STEREOCIS, Chem.BondStereo.STEREOTRANS)
    return sum(bond.GetStereo() in configured for bond in mol.GetBonds())


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('export_json')
    ap.add_argument('output_json')
    args = ap.parse_args()
    RDLogger.DisableLog('rdApp.*')
    raw = Path(args.export_json).read_bytes()
    rows = json.loads(raw)
    if len(rows) != 400 or [r['i'] for r in rows] != list(range(400)):
        raise ValueError('expected all 400 rows in input order')
    counts, added_types, details = Counter(), Counter(), []
    for row in rows:
        if 'error' in row:
            raise ValueError(f"WASM conversion failed for row {row['i']}: {row['error']}")
        before = Chem.MolFromSmiles(row['smiles'])
        after = Chem.MolFromMol2Block(row['mol2'])
        if before is None or after is None:
            raise ValueError(f"RDKit parse failed for row {row['i']}")
        first, second = Chem.MolToSmiles(before), Chem.MolToSmiles(after)
        if first == second:
            counts['exact'] += 1
            continue
        flags = []
        if Chem.MolToSmiles(before, isomericSmiles=False) != Chem.MolToSmiles(after, isomericSmiles=False):
            flags.append('nonisomeric_smiles_difference')
        else:
            matches = after.GetSubstructMatches(before, uniquify=False, useChirality=False, maxMatches=1000)
            if not matches:
                flags.append('mapping_failed')
            else:
                a, b = marked_atoms(before), marked_atoms(after)
                def difference(mapping):
                    mapped = {mapping[i] for i in a}
                    return (sum(mapping[i] not in b for i in a), len(b - mapped))
                mapping = min(matches, key=lambda m: (sum(difference(m)), *difference(m)))
                lost, added = difference(mapping)
                if lost:
                    flags.append('atom_stereo_lost')
                if added:
                    flags.append('atom_stereo_added')
                    mapped = {mapping[i] for i in a}
                    for idx in b - mapped:
                        atom = after.GetAtomWithIdx(idx)
                        added_types[f'{atom.GetSymbol()}:{atom.GetChiralTag()}'] += 1
            n1, n2 = stereo_bond_count(before), stereo_bond_count(after)
            if n1 > n2:
                flags.append('bond_stereo_count_lost')
            if n2 > n1:
                flags.append('bond_stereo_count_added')
            isotopes = lambda m: sorted((a.GetAtomicNum(), a.GetIsotope()) for a in m.GetAtoms() if a.GetIsotope())
            if isotopes(before) != isotopes(after):
                flags.append('isotope_difference')
            if not flags:
                flags.append('other_stereo_or_mapping')
        counts.update(flags)
        details.append({'i': row['i'], 'input': first, 'output': second, 'flags': flags})
    report = {'rdkit': rdBase.rdkitVersion, 'rows': len(rows), 'counts': dict(counts),
              'added_atom_types': dict(added_types), 'export_sha256': hashlib.sha256(raw).hexdigest(),
              'differences': details}
    Path(args.output_json).write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({k: v for k, v in report.items() if k != 'differences'}, indent=2))


if __name__ == '__main__':
    main()
