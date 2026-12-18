"""Check that the RDKit 3D stereo oracle detects deliberate inversions."""
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Geometry import Point3D

mol = Chem.MolFromSmiles('C[C@H](O)F')
Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
expected = mol.GetAtomWithIdx(1).GetProp('_CIPCode')
with_h = Chem.AddHs(mol)
assert AllChem.EmbedMolecule(with_h, randomSeed=42) == 0
for reflected in (False, True):
    copy = Chem.Mol(mol)
    conf = Chem.Conformer(copy.GetNumAtoms())
    for i in range(copy.GetNumAtoms()):
        p = with_h.GetConformer().GetAtomPosition(i)
        conf.SetAtomPosition(i, Point3D(-p.x if reflected else p.x, p.y, p.z))
    copy.AddConformer(conf)
    Chem.AssignStereochemistryFrom3D(copy, replaceExistingTags=True)
    Chem.AssignStereochemistry(copy, cleanIt=True, force=True)
    actual = copy.GetAtomWithIdx(1).GetProp('_CIPCode')
    assert (actual != expected) == reflected

for y, expected in [(-1, 'STEREOE'), (1, 'STEREOZ')]:
    mol = Chem.MolFromSmiles('C/C=C/C')
    conf = Chem.Conformer(4)
    for i, xyz in enumerate([(-1, 1, 0), (0, 0, 0), (1, 0, 0), (2, y, 0)]):
        conf.SetAtomPosition(i, Point3D(*xyz))
    mol.AddConformer(conf)
    Chem.AssignStereochemistryFrom3D(mol, replaceExistingTags=True)
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    assert str(mol.GetBondWithIdx(1).GetStereo()) == expected
print('3D CIP and E/Z sentinels passed')
