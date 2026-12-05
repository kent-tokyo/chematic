"""Enforce the known exposed-holdout allowlist for beta-lactam diagnostics."""
import unittest

from platinum_beta_lactam_probe import INDICES, resolve_selection


class BetaLactamSelectionTests(unittest.TestCase):
    def setUp(self):
        self.rows = [{'index': i, 'name': '4KR_4KOR_A' if i == 737 else f'record-{i}',
                      'split': 'holdout' if i == 737 else 'development'} for i in INDICES]

    def test_default_omits_holdout_and_reproduction_is_explicit(self):
        _, default = resolve_selection(self.rows, False)
        _, reproduction = resolve_selection(self.rows, True)
        self.assertNotIn(737, default)
        self.assertEqual(reproduction, INDICES)
        self.assertEqual(reproduction - default, {737})

    def test_missing_renamed_new_or_duplicate_holdouts_are_rejected(self):
        for rows in (self.rows[:-1], self.rows + [self.rows[0]],
                     [{**r, 'name': 'changed'} if r['index'] == 737 else r for r in self.rows],
                     [{**r, 'split': 'holdout'} if r['index'] == 1566 else r for r in self.rows]):
            with self.assertRaises(ValueError):
                resolve_selection(rows, True)


if __name__ == '__main__':
    unittest.main()
