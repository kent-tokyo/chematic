"""Restricted Gaussian ETDG Python binding and pinned reference examples."""
import json
import unittest
from pathlib import Path

import chematic


class SequentialGaussianEtdgTests(unittest.TestCase):
    def test_selected_coordinates_and_ensemble(self):
        path = (Path(__file__).resolve().parents[2] / 'chematic-3d/tests/fixtures/'
                'etdg-v4-sequential/rdkit-macos-arm64-2026.09.3.json')
        for row in json.loads(path.read_text()):
            with self.subTest(smiles=row['smiles']):
                mol = chematic.from_smiles(row['smiles']).add_hydrogens()
                opts = dict(et_version=4, use_basic_knowledge=False, random_seed=42)
                actual = mol.rdkit_embed(**opts)
                self.assertEqual(len(actual), len(row['coords']))
                self.assertLess(max(abs(a-b) for p, q in zip(actual, row['coords'])
                                    for a, b in zip(p, q)), 0.01)
                self.assertEqual(mol.rdkit_embed_multiple_confs(1, **opts)[0], actual)

    def test_full_v4_is_still_explicitly_unsupported(self):
        mol = chematic.from_smiles('CCCCO').add_hydrogens()
        with self.assertRaisesRegex(ValueError, 'without basic knowledge'):
            mol.rdkit_embed(et_version=4)


if __name__ == '__main__':
    unittest.main()
