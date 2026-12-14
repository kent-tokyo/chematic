#!/usr/bin/env python3
"""Compare RDKit-read stereo in baseline and candidate MOL blocks.

Run with the baseline chematic wheel installed and a JSONL produced by the
stereo_layout_probe example with --mol-block. Atom/bond indices follow the
original SMILES parse. This compares annotations on the supplied cases; it is
not a general stereo-equivalence proof.
"""
import argparse
import hashlib
import json
from pathlib import Path

import chematic
import chematic.chematic as native
from rdkit import Chem, RDLogger, rdBase


def annotations(mol):
    if mol is None:
        raise ValueError('RDKit could not parse a molecule or MOL block')
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    atoms = {str(a.GetIdx()): a.GetProp('_CIPCode') for a in mol.GetAtoms() if a.HasProp('_CIPCode')}
    bonds = {str(b.GetIdx()): str(b.GetStereo()) for b in mol.GetBonds()
             if b.GetStereo() in (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ)}
    return {'atoms': atoms, 'bonds': bonds}


def topology(mol):
    if mol is None:
        raise ValueError('RDKit could not parse a molecule or MOL block')
    atoms = [(a.GetAtomicNum(), a.GetIsotope(), a.GetFormalCharge()) for a in mol.GetAtoms()]
    bonds = sorted((min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()),
                    max(b.GetBeginAtomIdx(), b.GetEndAtomIdx()), str(b.GetBondType()))
                   for b in mol.GetBonds())
    return atoms, bonds


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('candidate', type=Path)
    args = parser.parse_args()
    RDLogger.DisableLog('rdApp.*')
    rows = [json.loads(line) for line in args.candidate.read_text().splitlines()]
    if not rows:
        parser.error('candidate is empty')
    changed, baseline_differs_from_source, candidate_differs_from_source = [], [], []
    for row in rows:
        if row.get('error') or not isinstance(row.get('mol_block'), str):
            parser.error(f"missing MOL block in row {row.get('row')}")
        smiles = row['smiles']
        original_mol = Chem.MolFromSmiles(smiles)
        before_mol = Chem.MolFromMolBlock(chematic.from_smiles(smiles).to_mol_block(), removeHs=False)
        after_mol = Chem.MolFromMolBlock(row['mol_block'], removeHs=False)
        if topology(original_mol) != topology(before_mol) or topology(original_mol) != topology(after_mol):
            parser.error(f"atom sequence or bond topology differs in row {row['row']}")
        original, before, after = map(annotations, (original_mol, before_mol, after_mol))
        if before != after:
            changed.append({'row': row['row'], 'before': before, 'after': after})
        if before != original:
            baseline_differs_from_source.append(row['row'])
        if after != original:
            candidate_differs_from_source.append(row['row'])
    result = {'rows': len(rows), 'baseline_version': chematic.__version__,
              'baseline_native_sha256': hashlib.sha256(Path(native.__file__).read_bytes()).hexdigest(),
              'candidate_sha256': hashlib.sha256(args.candidate.read_bytes()).hexdigest(),
              'rdkit': rdBase.rdkitVersion, 'changed': changed,
              'baseline_differs_from_source': baseline_differs_from_source,
              'candidate_differs_from_source': candidate_differs_from_source}
    print(json.dumps(result, indent=2))
    return 1 if changed else 0


if __name__ == '__main__':
    raise SystemExit(main())
