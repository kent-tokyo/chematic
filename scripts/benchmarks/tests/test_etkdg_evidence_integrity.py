import copy
import importlib.util
import math
from pathlib import Path
import unittest

import numpy as np
from rdkit import Chem

HERE = Path(__file__).resolve().parents[1]

def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module

probe = load('etkdg_evidence_probe', HERE / 'etkdg_wheel_quality_differential.py')
compare = load('etkdg_evidence_compare', HERE / 'compare_etkdg_quality_runs.py')
fixture = load('etkdg_evidence_fixture', HERE / 'tests/test_compare_etkdg_quality_runs.py')


class EvidenceIntegrityTests(unittest.TestCase):
    def test_incomplete_and_invalid_coordinate_arrays_rejected(self):
        good = [[0., 0., 0.], [1., 0., 0.]]
        for bad in ([], [[0., 0.]], [[0., 0., 0.]], [[0., 0., 0., 0.]],
                    [[math.nan, 0., 0.], [0., 0., 0.]],
                    [[math.inf, 0., 0.], [0., 0., 0.]],
                    [[True, False, True], [False, True, False]],
                    [['0', '0', '0'], ['1', '0', '0']]):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                probe.rmsd(good, bad)

    def test_coordinate_arithmetic_overflow_is_rejected(self):
        good = [[0., 0., 0.], [1., 0., 0.]]
        huge = [[1e308, 0., 0.], [-1e308, 0., 0.]]
        with self.assertRaises(ValueError):
            probe.rmsd(good, huge)

    def test_inferred_stereo_rejects_partial_coordinates(self):
        mol = Chem.MolFromSmiles('C[C@H](O)F')
        with self.assertRaises(ValueError):
            probe.inferred_labels(mol, [[0., 0., 0.]])

    def test_symmetry_rejects_bad_limits_and_coordinate_values(self):
        mol = Chem.MolFromSmiles('CC')
        points = [[0., 0., 0.], [1., 0., 0.]]
        for limit in (0, -1, True, 2_147_483_647):
            with self.subTest(limit=limit), self.assertRaises(ValueError):
                probe.symmetry_rmsd(mol, points, points, limit)
        with self.assertRaises(ValueError):
            probe.symmetry_rmsd(mol, points, [[math.inf, 0., 0.], [1., 0., 0.]])

    def test_symmetry_enumeration_respects_limit(self):
        mol = Chem.MolFromSmiles('CC(C)C')
        points = [[1., 0., 0.], [0., 0., 0.], [0., 2., 0.], [0., 0., 3.]]
        _, count, truncated = probe.symmetry_rmsd(mol, points, points, 1)
        self.assertLessEqual(count, 1)
        self.assertTrue(truncated)

    def test_sample_never_silently_shrinks(self):
        for size in (0, -1, 4, True):
            with self.subTest(size=size), self.assertRaises(ValueError):
                probe.sample_corpus(['C', 'N', 'O'], size, 7)
        with self.assertRaises(ValueError):
            probe.sample_corpus(['C', 'N', 'O'], 2, 7, exclude_seed=9)

    def test_changed_statuses_are_reported(self):
        base = fixture.sample()
        candidate = copy.deepcopy(base)
        candidate['cases'][0]['status'] = 'error'
        result = compare.compare(base, candidate)
        self.assertEqual(result['new_errors'], [0])
        result = compare.compare(candidate, base)
        self.assertEqual(result['new_successes'], [0])
        self.assertEqual(compare.compare(candidate, candidate)['shared_errors'], [0])

    def test_truncated_symmetry_upper_bound_is_not_a_definite_regression(self):
        base = fixture.sample()
        candidate = copy.deepcopy(base)
        base['cases'][0]['rmsd_heavy_symmetry_A'] = 0.0
        candidate['cases'][0]['symmetry_mappings_truncated'] = True
        result = compare.compare(base, candidate)['metrics']['rmsd_heavy_symmetry_A']
        self.assertEqual(result['candidate_unknown'], [0])
        self.assertEqual(result['lost'], [])
        reverse = compare.compare(candidate, base)['metrics']['rmsd_heavy_symmetry_A']
        self.assertEqual(reverse['baseline_unknown'], [0])
        self.assertEqual(reverse['gained'], [])
        candidate['cases'][0]['rmsd_heavy_symmetry_A'] = 0.0
        result = compare.compare(base, candidate)['metrics']['rmsd_heavy_symmetry_A']
        self.assertEqual(result['candidate_unknown'], [])
        self.assertEqual(result['candidate'], 1)

    def test_rejects_invalid_shared_metadata_even_when_both_sides_match(self):
        for key, bad in [('sample_size', True), ('sample_size', 0),
                         ('symmetry_max_matches', 0), ('sample_seed', False),
                         ('embed_seed', 0.5), ('rdkit', ''), ('python', ''),
                         ('platform', ''), ('corpus_sha256', '')]:
            with self.subTest(key=key):
                data = fixture.sample()
                data[key] = bad
                with self.assertRaises(ValueError):
                    compare.compare(data, data)

    def test_rejects_bad_rows_even_when_both_sides_match(self):
        edits = [lambda d: d['cases'][0].update(index=False),
                 lambda d: d['cases'][0].update(smiles=''),
                 lambda d: d['excluded'][0].update(reason=''),
                 lambda d: d['cases'][0].update(status='unknown'),
                 lambda d: d['cases'][0].update(symmetry_mappings_truncated=1),
                 lambda d: d['cases'][0].update(symmetry_mappings=10001),
                 lambda d: d['cases'][0].update(rmsd_heavy_A=True),
                 lambda d: d['cases'][0].update(rmsd_heavy_A=float('nan')),
                 lambda d: d['cases'][0].update(rmsd_heavy_A=-1)]
        for edit in edits:
            data = fixture.sample()
            edit(data)
            with self.assertRaises(ValueError):
                compare.compare(data, data)

    def test_rejects_inconsistent_or_unknown_stereo_labels(self):
        bad = [dict(specified=1, matched=2, inverted=[], unassigned=[]),
               dict(specified=1, matched=0, inverted=['a:9'], unassigned=[]),
               dict(specified=1, matched=0, inverted=['a:0'], unassigned=['a:0']),
               dict(specified=True, matched=0, inverted=[], unassigned=[])]
        for stereo in bad:
            data = fixture.sample()
            data['cases'][0]['chematic_stereo'] = stereo
            with self.subTest(stereo=stereo), self.assertRaises(ValueError):
                compare.compare(data, data)


if __name__ == '__main__':
    unittest.main()
