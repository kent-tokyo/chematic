"""Tests of the comparison harness, independent of a Chematic wheel."""
import contextlib
import io
import json
import math
import sys
import tempfile
import types
import unittest
from pathlib import Path
from unittest.mock import patch

import compare


class Molecule:
    def isotope_distribution(self, **kwargs):
        return [(10.1, 1.0), (11.1, 0.5)]

    def isotope_distribution_approximate(self, **kwargs):
        return {'peaks': [{'mass_da': 10.1, 'probability': 0.6},
                          {'mass_da': 11.2, 'probability': 0.3}],
                'discarded_probability': 0.1, 'retained_probability': 0.9,
                'mass_error_bound_da': 0.1, 'interactions': 2}


class ComparisonTests(unittest.TestCase):
    def test_grouping_and_normalization(self):
        bins = compare.nominal_envelope([(10.1, 2), (10.2, 1), (11.1, 3), (12.0, 0)])
        self.assertEqual(set(bins), {10, 11})
        self.assertAlmostEqual(bins[10][0], 0.5)
        self.assertAlmostEqual(bins[10][1], (10.1 * 2 + 10.2) / 3)
        row = compare.compare(Molecule())
        self.assertAlmostEqual(row['nominal_probability_l1'], 0)
        self.assertAlmostEqual(row['max_prominent_centroid_error_da'], 0.1)
        self.assertEqual(row['missing_nominal_bins'], [])

    def test_invalid_envelope_is_rejected(self):
        for peaks in ([], [(1, 0)], [(1, -1)], [(math.nan, 1)], [(1, math.inf)]):
            with self.subTest(peaks=peaks), self.assertRaises(ValueError):
                compare.nominal_envelope(peaks)

    def test_failures_are_reported_and_cause_nonzero_exit(self):
        def from_smiles(smiles):
            if smiles == 'bad':
                raise ValueError('invalid input')
            return Molecule()
        fake = types.SimpleNamespace(__version__='test', from_smiles=from_smiles)
        with tempfile.TemporaryDirectory() as directory:
            Path(directory, 'cases.json').write_text(json.dumps([
                {'name': 'good', 'smiles': 'good'}, {'name': 'bad', 'smiles': 'bad'}]))
            output = io.StringIO()
            with patch.object(compare, 'HERE', Path(directory)), \
                 patch.dict(sys.modules, {'chematic': fake}), \
                 patch.object(sys, 'argv', ['compare.py', '--candidate-revision', 'abc',
                                            '--wheel-sha256', '123']), \
                 contextlib.redirect_stdout(output):
                status = compare.main()
        report = json.loads(output.getvalue())
        self.assertEqual(status, 1)
        self.assertEqual(report['summary'], {'cases': 2, 'completed': 1, 'errors': 1})
        self.assertEqual(report['rows'][1]['error'], 'ValueError: invalid input')


if __name__ == '__main__':
    unittest.main()
