#!/usr/bin/env python3
"""Compare one explicit-H macrolactam bounds matrix against RDKit."""
import argparse
import hashlib
import json
import platform
import sys
from pathlib import Path

import chematic
import chematic.chematic as extension
import numpy as np
from rdkit import Chem, rdBase
from rdkit.Chem import AllChem

SMILES = 'O=C1CCCCCCCCCCN1'


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', required=True, type=Path)
    args = parser.parse_args()
    rd = Chem.AddHs(Chem.MolFromSmiles(SMILES))
    cm = chematic.from_smiles(SMILES).add_hydrogens()
    if [a[1] for a in cm.atom_table] != [a.GetAtomicNum() for a in rd.GetAtoms()]:
        raise ValueError('indexed elements differ')
    cm_bonds = sorted((min(i, j), max(i, j), order) for i, j, order, _ in cm.bond_table)
    rd_bonds = sorted((min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()),
                       max(b.GetBeginAtomIdx(), b.GetEndAtomIdx()), str(b.GetBondType()).upper())
                      for b in rd.GetBonds())
    if cm_bonds != rd_bonds:
        raise ValueError('indexed bonds differ')
    reference = AllChem.GetMoleculeBoundsMatrix(rd, set15bounds=True, doTriangleSmoothing=False,
                                                useMacrocycle14config=True)
    candidate = np.asarray(cm.rdkit_bounds_matrix(set15bounds=True, do_triangle_smoothing=False,
                                                   use_macrocycle_14_config=True))
    if candidate.shape != reference.shape:
        raise ValueError('matrix dimensions differ')
    differences = []
    for i, j in np.argwhere(candidate != reference):
        a, b = float(candidate[i, j]), float(reference[i, j])
        differences.append({'row': int(i), 'col': int(j), 'chematic': a, 'rdkit': b,
                            'chematic_hex': a.hex(), 'rdkit_hex': b.hex(),
                            'abs_diff': abs(a - b)})
    positions = [(0, 11), (11, 0), (10, 0), (0, 10)]
    checked = [{'row': i, 'col': j, 'chematic': float(candidate[i, j]),
                'rdkit': float(reference[i, j]),
                'equal_bits': float(candidate[i, j]).hex() == float(reference[i, j]).hex()}
               for i, j in positions]
    result = {'smiles': SMILES, 'python': sys.version.split()[0], 'platform': platform.platform(),
              'rdkit_version': rdBase.rdkitVersion, 'rdkit_extension_sha256': digest(rdBase.__file__),
              'chematic_extension_sha256': digest(extension.__file__), 'script_sha256': digest(__file__),
              'shape': list(candidate.shape), 'triangle_smoothing': False, 'set15bounds': True,
              'macrocycle14config': True, 'reference_checks': checked, 'differences': differences}
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + '\n')
    print(f'{len(differences)} differing cells; max absolute difference '
          f'{max((x["abs_diff"] for x in differences), default=0):.17g} Å')


if __name__ == '__main__':
    main()
