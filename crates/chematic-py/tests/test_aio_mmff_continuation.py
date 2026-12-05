import unittest
import chematic


class ContinuationTests(unittest.TestCase):
    def test_continues_only_unfinished_and_preserves_initial(self):
        mol = chematic.from_smiles('C[C@H](F)CCO').add_hydrogens()
        baseline = mol.etkdg_v4_aio_embed_seeds_mmff_checked([42, 43, 42], max_mmff_iters=1)
        report = mol.etkdg_v4_aio_embed_seeds_mmff_continued(
            [42, 43, 42], max_mmff_iters=1, continuation_mmff_iters=500)
        self.assertEqual(report['initial'], baseline)
        pending = [i for i, row in enumerate(baseline['entries']) if row['outcome'] == 'not_converged']
        self.assertTrue(pending)
        self.assertEqual(report['attempted_indices'], pending)
        self.assertTrue(set(report['accepted_indices']).issubset(pending))
        self.assertTrue(report['accepted_indices'])
        self.assertIsNotNone(report['final']['best_index'])
        for i in report['accepted_indices']:
            old, new = baseline['entries'][i], report['final']['entries'][i]
            self.assertLessEqual(new['energy'], old['energy'] + 1e-9)
            self.assertEqual(new['seed'], old['seed'])
        for i in set(range(len(baseline['entries']))) - set(report['accepted_indices']):
            self.assertEqual(baseline['entries'][i], report['final']['entries'][i])

    def test_zero_budget_and_unavailable_field(self):
        mol = chematic.from_smiles('CCCC').add_hydrogens()
        out = mol.etkdg_v4_aio_embed_seeds_mmff_continued([42], max_mmff_iters=1, continuation_mmff_iters=0)
        self.assertEqual(out['initial'], out['final'])
        self.assertEqual(out['attempted_indices'], [])
        boron = chematic.from_smiles('CB(C)C').add_hydrogens()
        out = boron.etkdg_v4_aio_embed_seeds_mmff_continued([42], continuation_mmff_iters=50)
        self.assertEqual(out['initial'], out['final'])
        self.assertEqual(out['attempted_indices'], [])
        self.assertEqual(out['final']['entries'][0]['outcome'], 'mmff_unavailable')


if __name__ == '__main__':
    unittest.main()
