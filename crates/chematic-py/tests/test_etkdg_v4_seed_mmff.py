"""Seed-ordered checked MMFF evaluation for experimental v4 embedding."""
import platform
import unittest
import chematic

class SeedMmffTests(unittest.TestCase):
    def test_seed_order_and_checked_ranking(self):
        mol = chematic.from_smiles('C[C@H](F)CCO').add_hydrogens()
        report = mol.etkdg_v4_aio_embed_seeds_mmff_checked([42, 43, 42], max_mmff_iters=500)
        rows = report['entries']
        self.assertEqual([row['seed'] for row in rows], [42, 43, 42])
        self.assertEqual(rows[0], rows[2])
        best = report['best_index']
        self.assertIsNotNone(best)
        self.assertEqual(rows[best]['outcome'], 'converged')
        energies = [r['energy'] for r in rows if r['outcome'] == 'converged']
        self.assertEqual(rows[best]['energy'], min(energies))
        self.assertTrue(all(r['attempts'] > 0 for r in rows))
        empty = mol.etkdg_v4_aio_embed_seeds_mmff_checked([])
        self.assertEqual(empty, {'entries': [], 'best_index': None})
        with self.assertRaises(ValueError):
            mol.etkdg_v4_aio_embed_seeds_mmff_checked([42, -1])

    def test_mmff_unavailable_is_visible_and_not_ranked(self):
        mol = chematic.from_smiles('CB(C)C').add_hydrogens()
        report = mol.etkdg_v4_aio_embed_seeds_mmff_checked([42])
        self.assertIsNone(report['best_index'])
        row = report['entries'][0]
        self.assertEqual(row['outcome'], 'mmff_unavailable')
        self.assertIsNone(row['energy'])
        self.assertIsNotNone(row['coordinates'])
        self.assertIsNotNone(row['force_field_error'])

    @unittest.skipUnless(platform.system() == 'Darwin' and platform.machine() == 'arm64', 'macOS arm64 regression case')
    def test_exhausted_embedding_stays_in_seed_position(self):
        mol = chematic.from_smiles('CC(C)(CO)CCCOc1ccc(OCCCC(C)(C)CO)c(-c2ccccc2)c1').add_hydrogens()
        report = mol.etkdg_v4_aio_embed_seeds_mmff_checked([42], max_iterations=5)
        self.assertEqual(report['entries'][0]['outcome'], 'embedding_exhausted')
        self.assertIsNone(report['entries'][0]['coordinates'])
        self.assertIsNone(report['best_index'])

if __name__ == '__main__':
    unittest.main()
