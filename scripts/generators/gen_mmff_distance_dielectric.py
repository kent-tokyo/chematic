#!/usr/bin/env python3
"""RDKit goldens for MMFF's distance-dependent dielectric model.

Reuses the molecules and coordinates of
``validation/openbabel_issues/mmff-dielectric/cases.json`` and records RDKit's
energy and gradient with ``SetMMFFDielectricModel(2)`` (DISTANCE) for both
MMFF variants and ε = 1, 4, plus a full ``Minimize(maxIts=2000)`` from an
ETKDGv3 embedding for a few flexible, polar molecules.
"""
import json
from pathlib import Path

from rdkit import Chem, rdBase
from rdkit.Chem import AllChem

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / 'validation/openbabel_issues/mmff-dielectric/cases.json'
OUT = ROOT / 'validation/openbabel_issues/mmff-distance-dielectric/cases.json'
MINIMIZE = ['OCCCC(=O)O', 'NCCCCC(=O)[O-]', 'O=C(N)c1ccccc1OCCO', 'CC(=O)NC(Cc1ccc(O)cc1)C(=O)NC']


def field(mol, variant, epsilon, conf_id=-1):
    props = AllChem.MMFFGetMoleculeProperties(mol, mmffVariant=variant)
    props.SetMMFFDielectricConstant(epsilon)
    props.SetMMFFDielectricModel(2)
    ff = AllChem.MMFFGetMoleculeForceField(mol, props, nonBondedThresh=100.,
                                           ignoreInterfragInteractions=False, confId=conf_id)
    ff.Initialize()
    return ff


def main():
    data = json.loads(SOURCE.read_text())
    cases = []
    for row in data['cases']:
        mol = Chem.AddHs(Chem.MolFromSmiles(row['smiles']))
        conf = Chem.Conformer(mol.GetNumAtoms())
        for i, xyz in enumerate(row['coords']):
            conf.SetAtomPosition(i, xyz)
        mol.AddConformer(conf)
        refs = []
        for variant in ('MMFF94', 'MMFF94s'):
            for epsilon in (1.0, 4.0):
                ff = field(mol, variant, epsilon)
                refs.append({'variant': variant, 'epsilon': epsilon, 'energy': ff.CalcEnergy(),
                             'gradient': list(ff.CalcGrad())})
        cases.append({'smiles': row['smiles'], 'coords': row['coords'], 'references': refs})
    minimized = []
    for smiles in MINIMIZE:
        mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
        params = AllChem.ETKDGv3()
        params.randomSeed = 42
        assert AllChem.EmbedMolecule(mol, params) == 0
        start = mol.GetConformer().GetPositions().tolist()
        ff = field(mol, 'MMFF94', 4.0)
        status = ff.Minimize(maxIts=2000)
        minimized.append({'smiles': smiles, 'epsilon': 4.0, 'start': start, 'status': status,
                          'energy': ff.CalcEnergy(), 'coords': list(ff.Positions())})
    for m in minimized:
        flat = m['coords']
        m['coords'] = [list(flat[i:i + 3]) for i in range(0, len(flat), 3)]
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps({'schema': 1, 'rdkit': rdBase.rdkitVersion, 'non_bonded_thresh': 100.0,
                               'ignore_interfrag': False, 'dielectric_model': 'distance',
                               'cases': cases, 'minimized': minimized}, indent=1) + '\n')


if __name__ == '__main__':
    main()
