"""Contract tests for the PubChem search benchmark runner."""
import argparse
import importlib.util
import json
import os
from pathlib import Path
import sys
import tempfile
import types
import unittest
from unittest import mock

SCRIPT = Path(__file__).resolve().parents[1] / 'bench_pubchem_similarity.py'
spec = importlib.util.spec_from_file_location('pubchem_runner', SCRIPT)
runner = importlib.util.module_from_spec(spec)
spec.loader.exec_module(runner)


class QueryValidationTests(unittest.TestCase):
    def good(self):
        return {'position': 1, 'cid': 42, 'smiles': 'CCO'}

    def test_valid_queries(self):
        query = self.good()
        self.assertEqual(runner.validate_queries([query], 2), [query])

    def test_non_array(self):
        with self.assertRaisesRegex(ValueError, 'nonempty JSON array'):
            runner.validate_queries({}, 2)

    def test_empty_array(self):
        with self.assertRaisesRegex(ValueError, 'nonempty JSON array'):
            runner.validate_queries([], 2)

    def test_non_object_entry(self):
        with self.assertRaisesRegex(ValueError, 'must be an object'):
            runner.validate_queries([3], 2)

    def test_position_type(self):
        for position in (True, '1', 1.0, None):
            with self.subTest(position=position), self.assertRaises(ValueError):
                runner.validate_queries([dict(self.good(), position=position)], 2)

    def test_position_bounds(self):
        for position in (-1, 2):
            with self.subTest(position=position), self.assertRaises(ValueError):
                runner.validate_queries([dict(self.good(), position=position)], 2)

    def test_duplicate_positions(self):
        with self.assertRaisesRegex(ValueError, 'unique'):
            runner.validate_queries([self.good(), self.good()], 2)

    def test_invalid_cid(self):
        for cid in (0, -1, True, '42', None):
            with self.subTest(cid=cid), self.assertRaises(ValueError):
                runner.validate_queries([dict(self.good(), cid=cid)], 2)

    def test_invalid_smiles_tokens(self):
        for smiles in ('', ' C', 'C C', 'C\nC', None):
            with self.subTest(smiles=smiles), self.assertRaises(ValueError):
                runner.validate_queries([dict(self.good(), smiles=smiles)], 2)


class HitValidationTests(unittest.TestCase):
    def test_order_preserved(self):
        self.assertEqual(runner.validate_hits([(1, .8), (0, 1.)], 2), [(1, .8), (0, 1.)])

    def test_out_of_range_ids(self):
        for idx in (-1, 2):
            with self.subTest(idx=idx), self.assertRaisesRegex(ValueError, 'outside'):
                runner.validate_hits([(idx, 1.0)], 2)

    def test_nonintegral_ids(self):
        for idx in (True, 1.5, '1'):
            with self.subTest(idx=idx), self.assertRaisesRegex(ValueError, 'not an integer'):
                runner.validate_hits([(idx, 1.0)], 2)

    def test_duplicate_ids(self):
        with self.assertRaisesRegex(ValueError, 'duplicate'):
            runner.validate_hits([(1, .8), (1, .9)], 2)

    def test_invalid_scores(self):
        for score in (float('nan'), float('inf'), -.1, 1.1):
            with self.subTest(score=score), self.assertRaisesRegex(ValueError, 'score'):
                runner.validate_hits([(0, score)], 2)


class OutputSafetyTests(unittest.TestCase):
    def test_rejects_input_alias(self):
        with tempfile.TemporaryDirectory() as d:
            source = Path(d) / 'in'
            source.write_text('input')
            with self.assertRaisesRegex(ValueError, 'aliases'):
                runner.validate_output(source, [source], True)
            self.assertEqual(source.read_text(), 'input')

    def test_rejects_hardlink_alias(self):
        with tempfile.TemporaryDirectory() as d:
            source, link = Path(d) / 'in', Path(d) / 'out'
            source.write_text('input')
            os.link(source, link)
            with self.assertRaisesRegex(ValueError, 'aliases'):
                runner.validate_output(link, [source], True)

    def test_refuses_unrequested_overwrite(self):
        with tempfile.TemporaryDirectory() as d:
            output = Path(d) / 'out'
            output.write_text('prior')
            with self.assertRaisesRegex(ValueError, 'exists'):
                runner.validate_output(output, [], False)
            runner.validate_output(output, [], True)

    def test_requires_output_parent(self):
        with tempfile.TemporaryDirectory() as d:
            with self.assertRaisesRegex(ValueError, 'parent'):
                runner.validate_output(Path(d) / 'missing' / 'out', [], False)

    def test_atomic_write_and_cleanup(self):
        with tempfile.TemporaryDirectory() as d:
            output = Path(d) / 'out.json'
            runner.atomic_write_json(output, [{'a': 1}])
            self.assertEqual(json.loads(output.read_text()), [{'a': 1}])
            with self.assertRaises(ValueError):
                runner.atomic_write_json(output, [{'a': float('nan')}])
            self.assertEqual(json.loads(output.read_text()), [{'a': 1}])
            self.assertEqual(list(Path(d).iterdir()), [output])

    def test_sha256_uses_file_bytes(self):
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / 'data'
            path.write_bytes(b'abc')
            self.assertEqual(runner.file_sha256(path), 'ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad')


class WorkerTests(unittest.TestCase):
    def args(self, directory, rows, query):
        root = Path(directory)
        corpus, queries = root / 'corpus', root / 'queries'
        corpus.write_text(rows)
        queries.write_text(json.dumps([query]))
        return argparse.Namespace(queries=queries, corpus=corpus, worker='base', block=0,
                                  limit=2, max_results=10, h5=root / 'index')

    def fake_module(self):
        class Index:
            @classmethod
            def from_smiles(cls, rows, fp):
                return cls()
            def __len__(self): return 2
            def failed_indices(self): return []
            def search_threshold(self, smiles, threshold, k): return [(1, 1.0)]
            def search(self, smiles, k): return [(1, 1.0)]
        return types.SimpleNamespace(PreparedFingerprintIndex=Index)

    def test_short_corpus_is_rejected(self):
        with tempfile.TemporaryDirectory() as d, mock.patch.dict(sys.modules, {'chematic': self.fake_module()}):
            args = self.args(d, 'C\n', {'position': 1, 'cid': 1, 'smiles': 'CC'})
            with self.assertRaisesRegex(ValueError, 'ended at row 1'):
                runner.worker(args)

    def test_invalid_corpus_token_is_rejected(self):
        with tempfile.TemporaryDirectory() as d, mock.patch.dict(sys.modules, {'chematic': self.fake_module()}):
            args = self.args(d, 'C\nC C\n', {'position': 1, 'cid': 1, 'smiles': 'CC'})
            with self.assertRaisesRegex(ValueError, 'invalid SMILES token'):
                runner.worker(args)

    def test_query_must_match_corpus_position(self):
        with tempfile.TemporaryDirectory() as d, mock.patch.dict(sys.modules, {'chematic': self.fake_module()}):
            args = self.args(d, 'C\nCC\n', {'position': 1, 'cid': 1, 'smiles': 'CO'})
            with self.assertRaisesRegex(ValueError, 'differs from corpus'):
                runner.worker(args)

    def test_worker_records_metadata_and_hits(self):
        with tempfile.TemporaryDirectory() as d, mock.patch.dict(sys.modules, {'chematic': self.fake_module()}):
            args = self.args(d, 'C\nCC\n', {'position': 1, 'cid': 1, 'smiles': 'CC'})
            result = runner.worker(args)
            self.assertEqual(result['records']['0.7'][0]['hits'], [(1, 1.0)])
            self.assertIn('python_version', result)
            self.assertIn('chematic', result['packages'])
            self.assertEqual(result['rows'], 2)


class ComparatorContracts(unittest.TestCase):
    def run_comparator(self, rows):
        import subprocess
        with tempfile.TemporaryDirectory() as d:
            source, output = Path(d) / 'input.json', Path(d) / 'output.json'
            source.write_text(json.dumps(rows))
            p = subprocess.run([sys.executable, str(SCRIPT.parent / 'compare_pubchem_similarity.py'), str(source), '--output', str(output)], capture_output=True, text=True)
            return p, json.loads(output.read_text()) if output.exists() else None

    def observation(self, arm):
        queries = [{'position': i, 'cid': i + 10, 'time_ns': 100, 'hits': [[i, 1.0]]} for i in [1, 0]]
        records = {t: queries for t in ('0.7', '0.9', '0.99', '1.0')}
        if arm != 'fpsim2':
            records['top10'] = queries
        return {'arm': arm, 'block': 1, 'rows': 2, 'records': records}

    def test_rotated_top10_queries_are_accepted(self):
        rows = [self.observation(arm) for arm in ('base', 'candidate', 'fpsim2')]
        p, output = self.run_comparator(rows)
        self.assertEqual(p.returncode, 0, p.stderr)
        self.assertEqual(output['mismatches'], [])

    def test_comparator_rejects_input_hash_mismatch(self):
        rows = [self.observation(arm) for arm in ('base', 'candidate', 'fpsim2')]
        for row in rows: row['input_hashes'] = {'corpus_sha256': 'x'}
        rows[-1]['input_hashes'] = {'corpus_sha256': 'y'}
        p, output = self.run_comparator(rows)
        self.assertNotEqual(p.returncode, 0)
        self.assertIsNone(output)
        self.assertIn('input hashes differ', p.stderr)

    def test_comparator_rejects_zero_time(self):
        rows = [self.observation(arm) for arm in ('base', 'candidate', 'fpsim2')]
        rows[0]['records']['0.7'][0]['time_ns'] = 0
        p, output = self.run_comparator(rows)
        self.assertNotEqual(p.returncode, 0)
        self.assertIn('invalid timing', p.stderr)

    def test_comparator_rejects_invalid_top10_order(self):
        rows = [self.observation(arm) for arm in ('base', 'candidate', 'fpsim2')]
        rows[0]['records']['top10'] = [dict(q) for q in rows[0]['records']['top10']]
        rows[0]['records']['top10'][0]['hits'] = [[0, .5], [1, .9]]
        p, output = self.run_comparator(rows)
        self.assertNotEqual(p.returncode, 0)
        self.assertIn('out of rank order', p.stderr)


class DriverIntegrationTests(unittest.TestCase):
    def test_three_arm_rotation_and_comparator(self):
        import subprocess
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            base, candidate, fps, rdkit = (root / x for x in ('base', 'candidate', 'fps', 'rdkit'))
            for p in (base, candidate, fps, rdkit): p.mkdir()
            chematic = """class PreparedFingerprintIndex:
 @classmethod
 def from_smiles(cls, rows, fp): return cls()
 def __len__(self): return 3
 def failed_indices(self): return []
 def search_threshold(self, smiles, threshold, k): return [(1, 1.0)]
 def search(self, smiles, k): return [(1, 1.0)]
"""
            (base / 'chematic.py').write_text(chematic)
            (candidate / 'chematic.py').write_text(chematic)
            (fps / 'FPSim2.py').write_text("""class FPSim2Engine:
 def __init__(self, path): self.fps = [0, 1, 2]
 def similarity(self, smiles, threshold, n_workers): return [{'mol_id': 2, 'coeff': 1.0}]
""")
            corpus, queries, h5, output = (root / x for x in ('corpus.smi', 'queries.json', 'index.h5', 'out.json'))
            corpus.write_text('C\nCC\nCO\n')
            queries.write_text(json.dumps([{'position': 0, 'cid': 1, 'smiles': 'C'}, {'position': 1, 'cid': 2, 'smiles': 'CC'}]))
            h5.write_bytes(b'fake index')
            cmd = [sys.executable, str(SCRIPT), '--corpus', str(corpus), '--queries', str(queries), '--h5', str(h5), '--base-site', str(base), '--candidate-site', str(candidate), '--fpsim2-site', str(fps), '--rdkit-site', str(rdkit), '--output', str(output), '--limit', '3', '--blocks', '2']
            p = subprocess.run(cmd, capture_output=True, text=True)
            self.assertEqual(p.returncode, 0, p.stderr)
            observations = json.loads(output.read_text())
            self.assertEqual(len(observations), 6)
            self.assertTrue(all(row['input_hashes'] == observations[0]['input_hashes'] for row in observations))
            summary = root / 'summary.json'
            p = subprocess.run([sys.executable, str(SCRIPT.parent / 'compare_pubchem_similarity.py'), str(output), '--output', str(summary)], capture_output=True, text=True)
            self.assertEqual(p.returncode, 0, p.stderr)
            self.assertEqual(json.loads(summary.read_text())['mismatches'], [])
            p = subprocess.run(cmd, capture_output=True, text=True)
            self.assertNotEqual(p.returncode, 0)
            self.assertEqual(len(json.loads(output.read_text())), 6)


if __name__ == '__main__':
    unittest.main()
