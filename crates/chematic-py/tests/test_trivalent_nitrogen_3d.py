import json
from pathlib import Path

import chematic


def test_nitrogen_3d_matches_carbon_proxy_fixture():
    fixture = (Path(__file__).resolve().parents[2] / 'chematic-3d' / 'tests' /
               'fixtures' / 'nitrogen-carbon-proxy-rdkit.json')
    rows = json.loads(fixture.read_text())
    assert len(rows) == 14
    for row in rows:
        mol = chematic.from_smiles(row['smiles']).add_hydrogens()
        report = mol.stereo_3d_diagnostics(row['coords'])
        center = next(item for item in report['atom_stereo'] if item['atom'] == row['atom'])
        assert center['status'] == row['expected'], (row['smiles'], row['reflected'])


def test_planar_trivalent_nitrogen_is_unevaluable():
    mol = chematic.from_smiles('C[N@](F)Cl')
    coords = [[1, 0, 0], [0, 0, 0], [0, 1, 0], [-1, -1, 0]]
    center = mol.stereo_3d_diagnostics(coords)['atom_stereo'][0]
    assert center['status'] == 'unevaluable'
    assert center['reason'] == 'DegenerateGeometry'


def test_nitrogen_with_h_remains_outside_scope():
    mol = chematic.from_smiles('[N@H]1C(F)C1Cl').add_hydrogens()
    coords = [[0, 0, 0] for _ in mol.atom_table]
    center = next(item for item in mol.stereo_3d_diagnostics(coords)['atom_stereo']
                  if item['atom'] == 0)
    assert center['status'] == 'unevaluable'
    assert center['reason'] == 'UnsupportedCoordination'
