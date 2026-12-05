from rdkit import Chem
from rdkit.Chem import rdCIPLabeler


def labels(molecule):
    mol = Chem.Mol(molecule)
    for obj in list(mol.GetAtoms()) + list(mol.GetBonds()):
        if obj.HasProp('_CIPCode'):
            obj.ClearProp('_CIPCode')
    rdCIPLabeler.AssignCIPLabels(mol)
    out = {f'a:{a.GetIdx()}': a.GetProp('_CIPCode') for a in mol.GetAtoms()
           if a.HasProp('_CIPCode')}
    for b in mol.GetBonds():
        if b.HasProp('_CIPCode'):
            i, j = sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))
            out[f'b:{i}:{j}'] = b.GetProp('_CIPCode')
    return out


def inferred(template, coordinates):
    mol = Chem.Mol(template)
    mol.RemoveAllConformers()
    conf = Chem.Conformer(mol.GetNumAtoms())
    conf.Set3D(True)
    for i, xyz in enumerate(coordinates):
        conf.SetAtomPosition(i, tuple(float(v) for v in xyz))
    mol.AddConformer(conf)
    Chem.AssignStereochemistryFrom3D(mol, replaceExistingTags=True)
    return labels(mol)


def stereo(expected, actual):
    return {'matched': sum(actual.get(k) == v for k, v in expected.items()),
            'inverted': [k for k, v in expected.items() if k in actual and actual[k] != v],
            'unassigned': [k for k in expected if k not in actual]}
