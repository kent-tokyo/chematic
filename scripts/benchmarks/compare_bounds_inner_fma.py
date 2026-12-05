#!/usr/bin/env python3
"""Compare two rdkit_bounds_dump JSONL outputs with a pinned RDKit wheel."""
import argparse
import collections
import hashlib
import json
import platform
import sys
from pathlib import Path

import chematic
import chematic.chematic as extension
import numpy as np
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import AllChem, rdDistGeom


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--baseline', required=True, type=Path)
    parser.add_argument('--candidate', required=True, type=Path)
    parser.add_argument('--output', required=True, type=Path)
    args = parser.parse_args()
    RDLogger.DisableLog('rdApp.*')
    baseline = [json.loads(s) for s in args.baseline.read_text().splitlines()]
    candidate = [json.loads(s) for s in args.candidate.read_text().splitlines()]
    if len(baseline) != len(candidate):
        raise ValueError('input lengths differ')
    rows = []
    for index, (old, new) in enumerate(zip(baseline, candidate)):
        smiles = old['smiles']
        if smiles != new['smiles']:
            raise ValueError(f'input ordering differs at {index}')
        row = {'index': index, 'smiles': smiles}
        try:
            ref = Chem.MolFromSmiles(smiles)
            if ref is None or len(Chem.GetMolFrags(ref)) != 1:
                row['status'] = 'invalid_or_multifragment'
                rows.append(row)
                continue
            ref = Chem.AddHs(ref)
            params = AllChem.ETKDGv3()
            params.randomSeed = 42
            # The leading reference macrolactam is included independently.
            if index and AllChem.EmbedMolecule(ref, params) != 0:
                row['status'] = 'rdkit_embed_failed'
                rows.append(row)
                continue
            cm = chematic.from_smiles(smiles).add_hydrogens()
            if [a[1] for a in cm.atom_table] != [a.GetAtomicNum() for a in ref.GetAtoms()]:
                raise ValueError('indexed atom mismatch')
            cb = sorted((min(i,j), max(i,j), o) for i,j,o,_ in cm.bond_table)
            rb = sorted((min(b.GetBeginAtomIdx(),b.GetEndAtomIdx()),
                         max(b.GetBeginAtomIdx(),b.GetEndAtomIdx()), str(b.GetBondType()).upper())
                        for b in ref.GetBonds())
            if len(cb) != len(rb) or any(
                a[:2] != b[:2] or (a[2] != b[2] and not
                    (b[2] == 'AROMATIC' and a[2] in ('SINGLE','DOUBLE','AROMATIC')))
                for a,b in zip(cb,rb)
            ):
                raise ValueError('indexed bond mismatch')
            row['status'], row['variants'] = 'ok', {}
            for name, macro in [('std', False), ('mac', True)]:
                for stage, smooth in [('raw', False), ('smooth', True)]:
                    key = f'{name}_{stage}'
                    reference = rdDistGeom.GetMoleculeBoundsMatrix(ref, set15bounds=True,
                        scaleVDW=False, doTriangleSmoothing=smooth, useMacrocycle14config=macro)
                    a = np.asarray(old[key],dtype=float).reshape(reference.shape)
                    b = np.asarray(new[key],dtype=float).reshape(reference.shape)
                    ad, bd = np.abs(a-reference), np.abs(b-reference)
                    row['variants'][key] = {'cells': int(reference.size),
                        'old_bad': int(np.count_nonzero(ad)), 'new_bad': int(np.count_nonzero(bd)),
                        'improved': int(np.count_nonzero(bd < ad)),
                        'worsened': int(np.count_nonzero(bd > ad)),
                        'old_max': float(ad.max()), 'new_max': float(bd.max())}
        except Exception as exc:
            row['status'], row['error'] = 'error', f'{type(exc).__name__}: {exc}'
        rows.append(row)
    result = {'python': sys.version.split()[0], 'platform': platform.platform(),
              'rdkit': rdBase.rdkitVersion, 'rdkit_extension_sha256': digest(rdBase.__file__),
              'chematic_extension_sha256': digest(extension.__file__), 'script_sha256': digest(__file__),
              'baseline_jsonl_sha256': digest(args.baseline), 'candidate_jsonl_sha256': digest(args.candidate),
              'aromatic_bond_policy': 'RDKit aromatic may correspond to chematic aromatic/single/double',
              'rows': rows}
    args.output.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print('statuses', collections.Counter(r['status'] for r in rows))
    for key in ['std_raw','std_smooth','mac_raw','mac_smooth']:
        v = [r['variants'][key] for r in rows if r['status']=='ok']
        print(key, 'exact', sum(r['old_bad']==0 for r in v), '->', sum(r['new_bad']==0 for r in v),
              'different cells', sum(r['old_bad'] for r in v), '->', sum(r['new_bad'] for r in v),
              'improved/worsened', sum(r['improved'] for r in v), sum(r['worsened'] for r in v))


if __name__ == '__main__':
    main()
