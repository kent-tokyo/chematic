#!/usr/bin/env python3
"""Generate RDKit carbon-proxy parity fixtures for tagged trivalent N.

The substituted carbon and its artificial H serve only as a tetrahedral
parity oracle. They are not a model of N energies or inversion barriers.
"""
import argparse
import json
from pathlib import Path

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdCIPLabeler

SOURCES = [
    'C[N@]1CC1F', 'C[N@@]1CC1F',
    'C1C[N@]2CC[C@H]1C2', 'C1C[N@@]2CC[C@H]1C2',
    'C1C[N@]2CC(C)C1C2', 'C1C[N@@]2CC(C)C1C2',
    'C[N@]1C(F)C1Cl', 'C[N@@]1C(F)C1Cl',
]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    RDLogger.DisableLog('rdApp.*')
    rows = []
    for smiles in SOURCES:
        molecule = Chem.AddHs(Chem.MolFromSmiles(smiles))
        rdCIPLabeler.AssignCIPLabels(molecule)
        centers = [a for a in molecule.GetAtoms() if a.GetAtomicNum() == 7
                   and a.GetDegree() == 3 and a.HasProp('_CIPCode')]
        if len(centers) != 1:
            raise ValueError(f'{smiles}: expected one RDKit-labeled N')
        center = centers[0]
        idx = center.GetIdx()
        declared_tag = center.GetChiralTag()
        neighbors = [atom.GetIdx() for atom in center.GetNeighbors()]
        params = AllChem.ETKDGv3()
        params.randomSeed = 42
        if AllChem.EmbedMolecule(molecule, params) != 0:
            print('embed failed', smiles)
            continue
        coordinates = molecule.GetConformer().GetPositions()
        vertices = coordinates[neighbors]
        normal = np.cross(vertices[1] - vertices[0], vertices[2] - vertices[0])
        normal /= np.linalg.norm(normal)
        signed_height = np.dot(coordinates[idx] - vertices[0], normal)
        for reflected in (False, True):
            points = coordinates.copy()
            if reflected:
                points[idx] -= 2 * signed_height * normal
            editable = Chem.RWMol(molecule)
            editable.GetAtomWithIdx(idx).SetAtomicNum(6)
            hydrogen = editable.AddAtom(Chem.Atom(1))
            editable.AddBond(idx, hydrogen, Chem.BondType.SINGLE)
            proxy = editable.GetMol()
            proxy.UpdatePropertyCache(strict=False)
            conformer = proxy.GetConformer()
            for i, point in enumerate(points):
                conformer.SetAtomPosition(i, point.tolist())
            directions = vertices - points[idx]
            directions /= np.linalg.norm(directions, axis=1)[:, None]
            phantom = -directions.sum(axis=0)
            phantom /= np.linalg.norm(phantom)
            conformer.SetAtomPosition(hydrogen, (points[idx] + phantom).tolist())
            Chem.AssignStereochemistryFrom3D(proxy, replaceExistingTags=True)
            found = proxy.GetAtomWithIdx(idx).GetChiralTag()
            expected = ('satisfied' if found == declared_tag else 'unevaluable'
                        if found == Chem.ChiralType.CHI_UNSPECIFIED else 'violated')
            rows.append({'smiles': smiles, 'atom': idx, 'reflected': reflected,
                         'tag': str(declared_tag), 'proxy_tag': str(found),
                         'expected': expected, 'coords': points.tolist()})
        print(smiles, 'index', idx, 'results', [row['expected'] for row in rows[-2:]])
    args.output.write_text(json.dumps(rows, indent=1) + '\n')


if __name__ == '__main__':
    main()
