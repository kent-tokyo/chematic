"""Compare axis labels and graph inventories on the generated CXSMILES set."""
import collections
import json
import sys

import chematic
from rdkit import Chem, RDLogger, rdBase

RDLogger.DisableLog("rdApp.*")
rows = json.load(open(sys.argv[1]))
counts = collections.Counter()
differences = []
for row in rows:
    ref = Chem.MolFromSmiles(row["cx"])
    mol, _ = chematic.from_cxsmiles(row["cx"])
    ref_atoms = [a.GetAtomicNum() for a in ref.GetAtoms()]
    atoms = [a[1] for a in mol.atom_table]
    ref_bonds = sorted((min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()),
                        max(b.GetBeginAtomIdx(), b.GetEndAtomIdx()),
                        "AROMATIC" if b.GetIsAromatic() else str(b.GetBondType()))
                       for b in ref.GetBonds())
    bonds = sorted((min(b[0], b[1]), max(b[0], b[1]), b[2]) for b in mol.bond_table)
    if ref_atoms != atoms or ref_bonds != bonds:
        raise ValueError(f"atom or bond graph mismatch at corpus row {row['i']}")
    axes = {tuple(sorted((a, b))) for a, b, _ in mol.rdkit_atropisomers()}
    actual = {','.join(map(str, sorted(x['bond_atoms']))): x['descriptor']
              for x in mol.cip_stereo() if x['descriptor'] in ('P', 'M', 'p', 'm')}
    for bond in sorted(set(actual) | set(row['labels'])):
        got, expected = actual.get(bond), row['labels'].get(bond)
        if got == expected:
            counts['equal'] += 1
            continue
        if got is None:
            category = 'label_missing' if tuple(map(int, bond.split(','))) in axes else 'axis_unread'
        else:
            category = 'extra' if expected is None else 'different'
        counts[category] += 1
        differences.append({'i': row['i'], 'bond': bond, 'rdkit': expected,
                            'chematic': got, 'classification': category})
print(json.dumps({'chematic': chematic.__version__, 'rdkit': rdBase.rdkitVersion,
                  'rows': len(rows), 'counts': counts}, indent=2))
with open(sys.argv[2], 'w') as output:
    json.dump(differences, output, indent=2, sort_keys=True)
    output.write('\n')
