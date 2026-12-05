"""Python binding for experimental torsions without basic knowledge."""
import json
import math
import unittest
from pathlib import Path

import chematic


class PlainEtdgTests(unittest.TestCase):
    def test_selected_rdkit_coordinates_and_multiple_entrypoint(self):
        fixture = (Path(__file__).resolve().parents[2] / 'chematic-3d/tests/fixtures/plain-etdg/'
                   'rdkit-macos-arm64-2026.09.3.json')
        for row in json.loads(fixture.read_text(encoding="utf-8")):
            with self.subTest(smiles=row['smiles']):
                mol = chematic.from_smiles(row['smiles']).add_hydrogens()
                kwargs = dict(random_seed=42, use_exp_torsion_angle_prefs=True,
                              use_basic_knowledge=False)
                coords = mol.rdkit_embed(**kwargs)
                self.assertEqual(len(coords), len(row['coords']))
                self.assertTrue(all(math.isfinite(x) for point in coords for x in point))
                self.assertLess(max(abs(a - b) for actual, expected in zip(coords, row['coords'])
                                    for a, b in zip(actual, expected)), .01)
                self.assertEqual(mol.rdkit_embed_multiple_confs(1, **kwargs)[0], coords)


if __name__ == '__main__':
    unittest.main()
