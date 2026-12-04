"""Restricted Gaussian ETDG Python binding and pinned reference examples."""
import json
import platform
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

    def test_sequential_v4_supports_basic_knowledge(self):
        mol = chematic.from_smiles('CCCCO').add_hydrogens()
        self.assertEqual(len(mol.rdkit_embed(et_version=4)), len(mol.atom_table))
        corrected = mol.etkdg_embed_corrected(et_version=4, random_seed=42)
        self.assertEqual(len(corrected), len(mol.atom_table))
        self.assertEqual(corrected, mol.etkdg_embed_corrected(et_version=4, random_seed=42))
        checked = mol.etkdg_embed_corrected_checked(et_version=4, max_seeds=2)
        self.assertEqual((checked['seed'], checked['attempts']), (42, 1))
        self.assertEqual(checked['coords'], corrected)
        with self.assertRaises(ValueError):
            chematic.from_smiles('[Na+]').etkdg_embed_corrected_checked()

    @unittest.skipUnless(platform.system() == 'Darwin' and platform.machine() == 'arm64',
                         'fixed attempts are verified on macOS arm64')
    def test_corrected_retry_reports_recovered_seed(self):
        mol = chematic.from_smiles(
            'COc1cc2c(cc1OC)C1C(=O)c3ccc4c(c3OC1CO2)C(C)(C)C=CO4'
        ).add_hydrogens()
        kwargs = dict(random_seed=42, max_iterations=1, et_version=4)
        self.assertIsNone(mol.etkdg_embed_corrected_retry(**kwargs, max_seeds=1))
        result = mol.etkdg_embed_corrected_retry(**kwargs, max_seeds=2)
        self.assertEqual((result['seed'], result['attempts']), (84, 2))
        self.assertEqual(result['coords'], mol.etkdg_embed_corrected(random_seed=84, max_iterations=1, et_version=4))
        with self.assertRaises(ValueError):
            mol.etkdg_embed_corrected_retry(max_seeds=17)

    @unittest.skipUnless(platform.system() == 'Darwin' and platform.machine() == 'arm64',
                         'fixed attempts are verified on macOS arm64')
    def test_checked_retry_rejects_contact_and_reports_seed(self):
        mol = chematic.from_smiles(
            'O=C([O-])CN1C(=O)c2c(c(C(=O)[O-])cc3ccccc23)S1(=O)=O'
        ).add_hydrogens()
        first = mol.etkdg_embed_corrected_checked(random_seed=42, et_version=4, max_seeds=1)
        self.assertIsNone(first['coords'])
        self.assertEqual((first['attempts'], first['geometry_rejections']), (1, 1))
        second = mol.etkdg_embed_corrected_checked(random_seed=42, et_version=4, max_seeds=2)
        self.assertEqual((second['seed'], second['attempts'], second['geometry_rejections']), (84, 2, 1))
        self.assertEqual(second['coords'], mol.etkdg_embed_corrected(random_seed=84, et_version=4))


if __name__ == '__main__':
    unittest.main()
