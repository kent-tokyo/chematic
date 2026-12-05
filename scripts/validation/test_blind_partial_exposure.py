"""Partial exposure keys can exclude matches, never clear nonmatches."""
import unittest
from rdkit import Chem, RDLogger
from blind_sdf_graph import graph_keys
from blind_partial_exposure import classify_partial, partial_keys

RDLogger.DisableLog('rdApp.*')


class PartialExposureTests(unittest.TestCase):
    def test_matches_single_and_multicomponent_graphs(self):
        key = graph_keys(Chem.MolFromSmiles('c1ccccc1'))['exact_sha256']
        for prior in ('c1ccccc1', 'c1ccccc1.[Na+]', '[13cH]1ccccc1'):
            row = partial_keys(prior)
            self.assertEqual(row['status'], 'partial')
            self.assertEqual(classify_partial(key, [row])['status'], 'excluded_overlap')

    def test_nonmatch_never_establishes_independence(self):
        key = graph_keys(Chem.MolFromSmiles('c1ccccc1'))['exact_sha256']
        self.assertEqual(classify_partial(key, [partial_keys('CCO')])['status'], 'unverified')
        self.assertEqual(classify_partial(key, [])['status'], 'unverified')
        self.assertEqual(partial_keys('not_a_smiles')['status'], 'unavailable')
        self.assertEqual(partial_keys('*C')['status'], 'unavailable')

    def test_malformed_keys_fail_closed(self):
        with self.assertRaises(ValueError):
            classify_partial('bad', [])
        with self.assertRaises(ValueError):
            classify_partial('a' * 64, [{'exact_component_sha256': ['bad']}])


if __name__ == '__main__':
    unittest.main()
