"""Contract checks for the PubChem similarity result comparator."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

SCRIPT = Path(__file__).resolve().parents[1] / 'compare_pubchem_similarity.py'


def observation(arm, hits):
    result = {'position': 7, 'cid': 42, 'time_ns': 100, 'hits': hits}
    records = {t: [result] for t in ('0.7', '0.9', '0.99', '1.0')}
    if arm != 'fpsim2':
        records['top10'] = [{'position': 7, 'cid': 42, 'time_ns': 100, 'hits': [[0, 1.0]]}]
    return {'arm': arm, 'block': 0, 'rows': 3, 'records': records}


class ComparePubchemSimilarityTests(unittest.TestCase):
    def run_comparator(self, rows):
        with tempfile.TemporaryDirectory() as tmp:
            source = Path(tmp) / 'input.json'
            output = Path(tmp) / 'output.json'
            source.write_text(json.dumps(rows))
            result = subprocess.run([sys.executable, str(SCRIPT), str(source), '--output', str(output)],
                                    text=True, capture_output=True, check=False)
            return result, json.loads(output.read_text()) if output.exists() else None

    def test_matching_ids_and_float32_tolerance(self):
        rows = [observation('base', [[0, 0.8], [2, 1.0]]),
                observation('candidate', [[0, 0.8], [2, 1.0]]),
                observation('fpsim2', [[0, 0.8000000119], [2, 1.0]])]
        process, result = self.run_comparator(rows)
        self.assertEqual(process.returncode, 0, process.stderr)
        self.assertEqual(result['threshold_query_comparisons'], 4)
        self.assertEqual(result['mismatches'], [])
        self.assertGreater(result['max_score_error'], 0)

    def test_missing_fpsim2_hit_is_reported(self):
        rows = [observation('base', [[0, 0.8], [2, 1.0]]),
                observation('candidate', [[0, 0.8], [2, 1.0]]),
                observation('fpsim2', [[0, 0.8]])]
        process, result = self.run_comparator(rows)
        self.assertEqual(process.returncode, 0, process.stderr)
        self.assertEqual(len(result['mismatches']), 4)
        self.assertTrue(all(x['kind'] == 'fpsim2_ids_differ' for x in result['mismatches']))

    def test_duplicate_and_invalid_scores_are_rejected(self):
        for bad in ([[0, 0.8], [0, 0.9]], [[0, float('nan')]]):
            with self.subTest(hits=bad):
                rows = [observation('base', [[0, 0.8]]),
                        observation('candidate', [[0, 0.8]]),
                        observation('fpsim2', bad)]
                process, result = self.run_comparator(rows)
                self.assertNotEqual(process.returncode, 0)
                self.assertIsNone(result)


if __name__ == '__main__':
    unittest.main()
