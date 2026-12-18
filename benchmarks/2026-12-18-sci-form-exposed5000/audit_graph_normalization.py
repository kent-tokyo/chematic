"""Audit raw versus RDKit-normalized Chematic bond representations."""
import collections
import json
import sys
from pathlib import Path
import chematic
from rdkit import Chem, rdBase

rdBase.DisableLog('rdApp.error')
HERE = Path(__file__).resolve().parent
cases = json.loads((HERE / 'input.json').read_text())['rows']
prior = json.loads(Path(sys.argv[1]).read_text())
rejected = {row['id'] for b in prior['batches'] for row in b.get('rows', [])
            if row['results']['chematic'].get('error') == 'ValueError: atom-indexed bond graph differs'}

def edges(mol):
    return {(min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()), max(b.GetBeginAtomIdx(), b.GetEndAtomIdx()), str(b.GetBondType())) for b in mol.GetBonds()}

rows = []
for case in cases:
    if case['id'] not in rejected:
        continue
    try:
        mol = chematic.from_smiles(case['smiles']).add_hydrogens()
        reference = Chem.AddHs(Chem.MolFromSmiles(case['smiles']))
        if [a[1] for a in mol.atom_table] != [a.GetAtomicNum() for a in reference.GetAtoms()]:
            raise ValueError('element order differs')
        if [a[2] for a in mol.atom_table] != [a.GetFormalCharge() for a in reference.GetAtoms()]:
            raise ValueError('atom charge differs')
        graph = Chem.RWMol()
        for atom in reference.GetAtoms():
            copy = Chem.Atom(atom)
            copy.SetIsAromatic(False)
            graph.AddAtom(copy)
        for a, b, label, _ in mol.bond_table:
            kind = {'SINGLE':Chem.BondType.SINGLE, 'DOUBLE':Chem.BondType.DOUBLE,
                    'TRIPLE':Chem.BondType.TRIPLE, 'AROMATIC':Chem.BondType.AROMATIC}[label]
            graph.AddBond(a, b, kind)
            if kind == Chem.BondType.AROMATIC:
                graph.GetAtomWithIdx(a).SetIsAromatic(True)
                graph.GetAtomWithIdx(b).SetIsAromatic(True)
        normalized = graph.GetMol()
        Chem.SanitizeMol(normalized)
        status = 'normalized_match' if edges(normalized) == edges(reference) else 'different_after_normalization'
    except Exception as exc:
        status = f'{type(exc).__name__}: {exc}'
    rows.append({'id':case['id'], 'status':status})
print(json.dumps({'status_counts':dict(collections.Counter(row['status'] for row in rows)), 'rows':rows}, indent=2))
