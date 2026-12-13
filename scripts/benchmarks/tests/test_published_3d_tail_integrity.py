import importlib.util
import json
import math
from pathlib import Path
from types import SimpleNamespace
import unittest
import tempfile

MODULE = Path(__file__).resolve().parents[1] / "bench_published_3d_tail.py"
spec = importlib.util.spec_from_file_location("bench_published_3d_tail", MODULE)
b = importlib.util.module_from_spec(spec)
spec.loader.exec_module(b)


class RunIntegrityTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.args = SimpleNamespace(attempts=10, budget=60., grace=120., jobs=1,
                                    limit=None, scorer=None, set="categories",
                                    prepared_mmff_only=False)
        self.rows = [{"name": "ethane", "smiles": "CC", "category": "test"}]
        self.arms = [["chematic-test", str(self.root)]]

    def check(self):
        b.validate_run(self.args, self.rows, self.arms)

    def test_valid_run(self):
        self.check()

    def test_invalid_run_settings(self):
        for field, value in [("attempts", 0), ("attempts", -1), ("attempts", 2_147_483_647),
                             ("budget", 0), ("budget", float("nan")),
                             ("budget", float("inf")), ("grace", -1),
                             ("grace", float("nan")), ("jobs", 0), ("limit", 0)]:
            with self.subTest(field=field, value=value):
                original = getattr(self.args, field)
                setattr(self.args, field, value)
                with self.assertRaises(ValueError):
                    self.check()
                setattr(self.args, field, original)

    def test_invalid_arms(self):
        for arms in [[], [["rdkit-only"]], [["unknown", str(self.root)]],
                     [["rdkit", ""]], [["rdkit", str(self.root / "absent")]],
                     [["rdkit", str(self.root)], ["rdkit", str(self.root)]]]:
            with self.subTest(arms=arms):
                self.arms = arms
                with self.assertRaises(ValueError):
                    self.check()

    def test_invalid_corpus(self):
        for rows in [[], [{"name": "", "smiles": "C"}], [{"name": "x", "smiles": ""}],
                     [{"name": "x", "smiles": "C"}, {"name": "x", "smiles": "N"}]]:
            with self.subTest(rows=rows):
                self.rows = rows
                with self.assertRaises(ValueError):
                    self.check()

    def test_macro_requires_reference(self):
        self.args.set = "macro_pdb"
        with self.assertRaises(ValueError):
            self.check()

    def test_resume_identity_changes_with_run_inputs(self):
        baseline = b.run_identity(self.args, self.rows, self.arms)
        for field, value in [("attempts", 11), ("budget", 61), ("grace", 121), ("jobs", 2),
                             ("prepared_mmff_only", True), ("set", "macro_pdb")]:
            with self.subTest(field=field):
                old = getattr(self.args, field)
                setattr(self.args, field, value)
                self.assertNotEqual(baseline, b.run_identity(self.args, self.rows, self.arms))
                setattr(self.args, field, old)
        self.rows[0]["smiles"] = "CCC"
        self.assertNotEqual(baseline, b.run_identity(self.args, self.rows, self.arms))

    def test_distribution_record_change_invalidates_resume(self):
        dist = self.root / "chematic-1.0.dist-info"
        dist.mkdir()
        (dist / "METADATA").write_text("Name: chematic\nVersion: 1.0\n")
        (dist / "RECORD").write_text("chematic.py,sha256=first,1\n")
        before = b.run_identity(self.args, self.rows, self.arms)
        (dist / "RECORD").write_text("chematic.py,sha256=second,1\n")
        self.assertNotEqual(before, b.run_identity(self.args, self.rows, self.arms))

    def test_missing_scorer_path_is_rejected(self):
        self.args.scorer = str(self.root / "missing")
        with self.assertRaises(ValueError):
            self.check()

    def test_checkpoint_roundtrip_and_foreign_data(self):
        identity = b.run_identity(self.args, self.rows, self.arms)
        entry = {"run_identity": identity, "name": "ethane", "arm": "chematic-test",
                 "result": {"outcome": "ok", "scored": []}}
        path = self.root / "checkpoint"
        for entries, succeeds in [([entry], True), ([entry, entry], False),
                                  ([entry | {"run_identity": "other"}], False),
                                  ([entry | {"name": "unknown"}], False),
                                  ([entry | {"arm": "other"}], False),
                                  ([entry | {"result": {}}], False)]:
            path.write_text("".join(json.dumps(item) + "\n" for item in entries))
            results = {"ethane": {}}
            with self.subTest(entries=entries):
                if succeeds:
                    b.load_partial(path, identity, results, {"chematic-test"})
                    self.assertEqual(results["ethane"]["chematic-test"]["outcome"], "ok")
                else:
                    with self.assertRaises(ValueError):
                        b.load_partial(path, identity, results, {"chematic-test"})

    def test_incomplete_and_invalid_checkpoint_are_rejected(self):
        path = self.root / "checkpoint"
        for text in ['{"run_identity": "x"}', 'not-json\n']:
            path.write_text(text)
            with self.assertRaises(ValueError):
                b.load_partial(path, "x", {"ethane": {}}, {"chematic-test"})

    def test_coordinate_shape_and_finiteness(self):
        b.validate_coordinates([[1., 2., 3.]], 1)
        for coordinates in [[], [[1., 2.]], [[1., 2., 3., 4.]],
                            [[math.nan, 0., 0.]], [[math.inf, 0., 0.]],
                            [[True, 0., 0.]], [["1", 0., 0.]]]:
            with self.subTest(coordinates=coordinates), self.assertRaises(ValueError):
                b.validate_coordinates(coordinates, 1)

    def test_worker_stream_keeps_completed_records_on_truncation(self):
        path = self.root / "worker.jsonl"
        records = [{"version": "1.0"}, {"ff": "MMFF94"},
                   {"attempt": 0, "seed": 42, "embed_ns": 10, "ok": False}]
        path.write_text("".join(json.dumps(x) + "\n" for x in records) + '{"attempt":')
        got, error = b.read_worker_records(path)
        self.assertEqual(got, records)
        self.assertIn("incomplete line", error)

    def test_worker_stream_rejects_wrong_seed_and_invalid_timing(self):
        path = self.root / "worker.jsonl"
        prefix = [{"version": "1.0"}, {"ff": "MMFF94"}]
        for record in [{"attempt": 0, "seed": 43, "embed_ns": 1, "ok": False},
                       {"attempt": 0, "seed": 42, "embed_ns": -1, "ok": False},
                       {"attempt": 0, "seed": 42, "embed_ns": 1, "ok": 1}]:
            path.write_text("".join(json.dumps(x) + "\n" for x in prefix + [record]))
            got, error = b.read_worker_records(path)
            self.assertEqual(got, prefix)
            self.assertIsNotNone(error)

    def test_force_field_is_recorded_per_attempt(self):
        attempt = {"attempt": 0, "embed_ns": 1, "opt_ns": 1, "ok": True,
                   "status": 1, "stereo_ok": True, "force_field": "UFF"}
        result = {"outcome": "ok", "ff": "MMFF94", "scored": [attempt]}
        result_map = {"ethane": {"rdkit-test": result}}
        summary = b.summarize(self.rows, result_map, ["rdkit-test"], "categories")
        self.assertEqual(summary["rdkit-test"]["mmff_not_converged"], 0)

    def test_uff_failure_does_not_count_as_mmff_nonconvergence(self):
        attempt = {"attempt": 0, "embed_ns": 1, "opt_ns": 1, "ok": True,
                   "status": 1, "stereo_ok": True}
        result = {"outcome": "ok", "ff": "UFF", "scored": [attempt]}
        summary = b.summarize(self.rows, {"ethane": {"rdkit-test": result}}, ["rdkit-test"], "categories")
        self.assertEqual(summary["rdkit-test"]["mmff_not_converged"], 0)
        result["ff"] = "MMFF94"
        summary = b.summarize(self.rows, {"ethane": {"rdkit-test": result}}, ["rdkit-test"], "categories")
        self.assertEqual(summary["rdkit-test"]["mmff_not_converged"], 1)


if __name__ == "__main__":
    unittest.main()
