"""Compute fixed-atom alignment and assigned-stereo checks for the sample."""
import json
import sys
from rdkit import Chem
from rdkit.Chem import rdMolAlign

fixture = json.load(open(sys.argv[1]))
report = {v['index']: v for v in json.load(open(sys.argv[2]))}
results = []
for row in fixture:
    entry = report[row['index']]
    if 'skip' in row or row['result'] < 0 or not entry.get('accepted', False):
        continue
    mol = Chem.AddHs(Chem.MolFromSmiles(row['smiles']))
    expected_atom = {a.GetIdx(): a.GetProp('_CIPCode') for a in mol.GetAtoms() if a.HasProp('_CIPCode') and a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED}
    expected_bond = {b.GetIdx(): str(b.GetStereo()) for b in mol.GetBonds() if b.GetStereo() in (Chem.BondStereo.STEREOE,Chem.BondStereo.STEREOZ)}
    def conformation(coords):
        m = Chem.Mol(mol)
        conf = Chem.Conformer(m.GetNumAtoms()); conf.Set3D(True)
        for i,p in enumerate(coords): conf.SetAtomPosition(i,p)
        m.AddConformer(conf)
        Chem.AssignStereochemistryFrom3D(m,0,True)
        Chem.AssignStereochemistry(m,cleanIt=True,force=True)
        atom = {i: m.GetAtomWithIdx(i).GetProp('_CIPCode') if m.GetAtomWithIdx(i).HasProp('_CIPCode') else None for i in expected_atom}
        bond = {i:str(m.GetBondWithIdx(i).GetStereo()) for i in expected_bond}
        return m,atom,bond
    actual,actual_atom,actual_bond = conformation(entry['coordinates'])
    reference,ref_atom,ref_bond = conformation(row['coordinates'])
    aligned = rdMolAlign.AlignMol(actual,reference,atomMap=[(i,i) for i in range(actual.GetNumAtoms())])
    results.append({'index':row['index'],'aligned_rmsd':aligned,'assigned_atom_count':len(expected_atom),'assigned_bond_count':len(expected_bond),
                    'atom_expected':expected_atom,'atom_chematic':actual_atom,'atom_wheel':ref_atom,
                    'bond_expected':expected_bond,'bond_chematic':actual_bond,'bond_wheel':ref_bond})
with open(sys.argv[3],'w') as out: json.dump(results,out,indent=2); out.write('\n')
