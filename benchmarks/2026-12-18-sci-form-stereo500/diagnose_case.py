"""Repeat the stereo discrepancy with atom-indexed graph checks."""
import json
import sys
from pathlib import Path
import sci_form
from rdkit import Chem
from rdkit.Geometry import Point3D

cases = json.loads((Path(__file__).resolve().parent / 'input.json').read_text())['rows']
case = next(row for row in cases if row['id'] == int(sys.argv[1]))
mol = Chem.MolFromSmiles(case['smiles'])
Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
expected = {a.GetIdx(): a.GetProp('_CIPCode') for a in mol.GetAtoms() if a.HasProp('_CIPCode')}
explicit = Chem.AddHs(mol)
elements = [a.GetAtomicNum() for a in explicit.GetAtoms()]
bonds = {(min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()), max(b.GetBeginAtomIdx(), b.GetEndAtomIdx()), str(b.GetBondType())) for b in explicit.GetBonds()}
runs = []
for _ in range(3):
    result = sci_form.embed(case['smiles'], 42)
    same_elements = list(result.elements) == elements
    same_bonds = {(min(a, b), max(a, b), kind) for a, b, kind in result.bonds} == bonds
    coords = result.coords
    test = Chem.Mol(mol)
    conformer = Chem.Conformer(test.GetNumAtoms())
    for i in range(test.GetNumAtoms()):
        conformer.SetAtomPosition(i, Point3D(*coords[3*i:3*i+3]))
    test.AddConformer(conformer)
    Chem.AssignStereochemistryFrom3D(test, replaceExistingTags=True)
    Chem.AssignStereochemistry(test, cleanIt=True, force=True)
    observed = {a.GetIdx(): a.GetProp('_CIPCode') for a in test.GetAtoms() if a.HasProp('_CIPCode')}
    runs.append({'element_order_match': same_elements, 'bond_graph_match': same_bonds,
                 'expected': expected, 'observed': observed})
print(json.dumps({'id': case['id'], 'smiles':case['smiles'], 'seed':42,
                  'sci_form':sci_form.__version__, 'runs':runs}, indent=2))
