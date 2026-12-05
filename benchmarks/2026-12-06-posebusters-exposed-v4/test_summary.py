"""Check denominators, cutoffs, paired cases and refusal accounting."""
import unittest
from summarize import summarize


def case(candidate, rdkit, candidate_oracle=None, rdkit_oracle=None):
    return {'candidate': [{'outcome': 'converged', 'stereo': {'matched': 1, 'inverted': [], 'unassigned': []}}],
            'rdkit': [{'outcome': 'not_eligible', 'stereo': {'matched': 0, 'inverted': ['a'], 'unassigned': []}}],
            'candidate_best_rmsd_A': candidate, 'rdkit_best_rmsd_A': rdkit,
            'candidate_oracle_rmsd_A': candidate_oracle, 'rdkit_oracle_rmsd_A': rdkit_oracle,
            'candidate_reported_best_index': 0, 'candidate_best_index': 0}


class SummaryTests(unittest.TestCase):
    def test_failures_and_paired_near_cases(self):
        rows = [case(1.0, 1.1, .5, 1.1), case(2.1, .9, 1.1, .8), {'error': 'failed'}]
        rows[0]['seed_pairs'] = [{'max_abs_delta_A': .009, 'heavy_rmsd_A': .01},
                                 {'max_abs_delta_A': .01, 'heavy_rmsd_A': .009}]
        result = summarize(rows)
        counts = result['counts']
        self.assertEqual(counts['inputs'], 3)
        self.assertEqual(counts['evaluation_errors'], 1)
        self.assertEqual(counts['paired_selected'], 2)
        self.assertEqual(counts['paired_seed_conformers'], 2)
        self.assertEqual(counts['paired_seed_unaligned_below_0_01A'], 1)
        self.assertEqual(counts['paired_seed_heavy_rmsd_below_0_01A'], 1)
        self.assertEqual(counts['candidate_only_near_1A'], 1)
        self.assertEqual(counts['rdkit_only_near_1A'], 1)
        self.assertEqual(counts['candidate_near_2A'], 1)
        self.assertEqual(counts['candidate_oracle_near_1A'], 1)
        self.assertEqual(counts['rdkit_stereo_inverted'], 2)
        self.assertEqual(result['seed_outcomes']['rdkit']['not_eligible'], 2)

    def test_nonfinite_coordinates_are_not_summarized(self):
        with self.assertRaisesRegex(ValueError, 'nonfinite'):
            summarize([case(float('nan'), 1.)])


if __name__ == '__main__':
    unittest.main()
