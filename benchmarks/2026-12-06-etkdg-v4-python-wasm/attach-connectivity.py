"""Attach chematic's indexed bond endpoints to an existing measurement."""
import json
import sys
from pathlib import Path
import chematic
manifest=json.loads(Path(sys.argv[1]).read_text())
data=json.loads(Path(sys.argv[2]).read_text())
smiles={x['index']:x['smiles'] for x in manifest['cases']}
for row in data['rows']:
    if not row['ok']: continue
    mol=chematic.from_smiles(smiles[row['index']]).add_hydrogens()
    atoms=[a[1] for a in mol.atom_table]
    if atoms != row['atoms']: raise ValueError(f'atom order changed: {row["index"]}')
    row['edges']=sorted([min(a,b),max(a,b)] for a,b,_,_ in mol.bond_table)
Path(sys.argv[3]).write_text(json.dumps(data,indent=2)+'\n')
