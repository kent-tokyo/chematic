import copy
import importlib.util
import json
import math
import contextlib
import io
import sys
from types import SimpleNamespace
from unittest.mock import patch
from pathlib import Path
import tempfile
import unittest

PATH = Path(__file__).resolve().parents[1] / "bench_similarity_near_threshold.py"
spec = importlib.util.spec_from_file_location("near_threshold", PATH)
b = importlib.util.module_from_spec(spec)
spec.loader.exec_module(b)


def queries():
    return {"near": [{"pool_position": 0, "smiles": "CC", "best": 0.995}],
            "random": [{"pool_position": 1, "smiles": "CCC", "best": 0.5}]}


def records(blocks=2):
    out = []
    for block in range(blocks):
        for arm in b.ARMS:
            rows = [{"set": group, "i": 0, "threshold": threshold, "ms": 0.01,
                     "hits": [[0, 1.0]]} for group in ("near", "random")
                    for threshold in b.THRESHOLDS]
            out.append({"block": block, "arm": arm, "dataset_signature": "sig", "build_s": 1.,
                        "load_s": 0., "peak_rss": 1, "queries": rows,
                        "toolkit_version": "1.0", "host": {"platform": "test", "python": "3"},
                        "rss_unit": "bytes",
                        "first_query": {"set": "near", "i": 0, "threshold": 0.99,
                                        "ms": 0.1, "hits": 1, "hit_pairs": [[0, 1.0]]}})
    return out


class EvidenceTests(unittest.TestCase):
    def compare(self, raw):
        return b.compare_records(raw, queries(), 3, "sig")

    def test_complete_records_are_compared_in_every_block(self):
        got = self.compare(records())
        self.assertEqual(got["chematic-sorted"]["queries_compared"], 12)
        self.assertEqual(got["chematic-sorted"]["query_id_mismatches"], 0)

    def test_mismatch_in_second_block_is_visible(self):
        raw = records()
        row = next(r for r in raw if r["block"] == 1 and r["arm"] == "chematic-sorted")
        row["queries"][0]["hits"] = [[1, 1.0]]
        self.assertEqual(self.compare(raw)["chematic-sorted"]["query_id_mismatches"], 1)

    def test_score_difference_is_not_hidden_by_rounding(self):
        raw = records()
        row = next(r for r in raw if r["block"] == 1 and r["arm"] == "chematic-sorted")
        row["queries"][0]["hits"] = [[0, 0.999998]]
        got = self.compare(raw)["chematic-sorted"]
        self.assertEqual(got["query_score_mismatches"], 1)
        self.assertGreater(got["max_score_difference"], 1e-6)

    def test_incomplete_or_duplicate_block_is_rejected(self):
        raw = records()
        for changed in (raw[:-1], raw + [copy.deepcopy(raw[0])], [r for r in raw if r["block"] == 1]):
            with self.subTest(length=len(changed)), self.assertRaises(ValueError):
                self.compare(changed)

    def test_missing_extra_and_duplicate_query_are_rejected(self):
        for mode in ("missing", "extra", "duplicate"):
            raw = records()
            if mode == "missing":
                raw[0]["queries"].pop()
            elif mode == "duplicate":
                raw[0]["queries"].append(copy.deepcopy(raw[0]["queries"][0]))
            else:
                raw[0]["queries"][0]["i"] = 99
            with self.subTest(mode=mode), self.assertRaises(ValueError):
                self.compare(raw)

    def test_dataset_identity_mismatch_is_rejected(self):
        raw = records()
        raw[-1]["dataset_signature"] = "different"
        with self.assertRaises(ValueError):
            self.compare(raw)

    def test_reference_drift_is_not_reported_as_agreement(self):
        raw = records()
        ref = next(r for r in raw if r["block"] == 1 and r["arm"] == "fpsim2")
        ref["queries"][0]["hits"] = [[1, 1.0]]
        with self.assertRaisesRegex(ValueError, "reference results changed"):
            self.compare(raw)

    def test_toolkit_or_host_changes_across_blocks_are_rejected(self):
        for field, replacement in [("toolkit_version", "other"),
                                   ("host", {"platform": "other"}), ("rss_unit", "KiB")]:
            raw = records()
            raw[-1][field] = replacement
            with self.subTest(field=field), self.assertRaises(ValueError):
                self.compare(raw)

    def test_first_search_must_agree_with_repeated_query(self):
        raw = records()
        raw[0]["first_query"]["hit_pairs"] = []
        raw[0]["first_query"]["hits"] = 0
        with self.assertRaisesRegex(ValueError, "first query results"):
            self.compare(raw)

    def test_invalid_hit_ids_scores_and_thresholds_are_rejected(self):
        for hits in ([[0, 1.], [0, 1.]], [[3, 1.]], [[-1, 1.]], [[0, math.nan]],
                     [[0, math.inf]], [[0, 1.01]], [[0, 0.8]], [[True, 1.]]):
            with self.subTest(hits=hits), self.assertRaises(ValueError):
                b.valid_hits(hits, 3, 0.9)

    def test_invalid_timings_are_rejected(self):
        for field in ("build_s", "load_s", "peak_rss"):
            raw = records()
            raw[0][field] = math.nan
            with self.subTest(field=field), self.assertRaises(ValueError):
                self.compare(raw)
        raw = records()
        raw[0]["queries"][0]["ms"] = -1
        with self.assertRaises(ValueError):
            self.compare(raw)

    def test_dataset_content_and_signature(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)
            (path / "db.smi").write_text("C\nCC\n")
            (path / "queries.json").write_text(json.dumps(queries()))
            db, _, signature = b.dataset_inputs(path)
            self.assertEqual(db, ["C", "CC"])
            (path / "db.smi").write_text("C\nCCC\n")
            self.assertNotEqual(signature, b.dataset_inputs(path)[2])
            (path / "db.smi").write_text("C\n\n")
            with self.assertRaises(ValueError):
                b.dataset_inputs(path)

    def test_report_surfaces_second_block_mismatch(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)
            (path / "db.smi").write_text("C\nCC\nCCC\n")
            (path / "queries.json").write_text(json.dumps(queries()))
            signature = b.dataset_inputs(path)[2]
            raw = records()
            for row in raw:
                row["dataset_signature"] = signature
            changed = next(row for row in raw if row["block"] == 1 and row["arm"] == "chematic-sorted")
            changed["queries"][0]["hits"] = [[1, 1.0]]
            (path / "raw.json").write_text(json.dumps(raw))
            with patch.dict(sys.modules, {"chematic": SimpleNamespace(__version__="test")}), contextlib.redirect_stdout(io.StringIO()):
                b.report(SimpleNamespace(out=path))
            summary = json.loads((path / "summary.json").read_text())
            self.assertEqual(summary["arms"]["chematic-sorted"]["query_id_mismatches"], 1)
            self.assertEqual(summary["arms"]["chematic-sorted"]["queries_compared"], 12)

    def test_bad_query_metadata_is_rejected(self):
        for group, edit in [("near", {"best": 0.8}), ("near", {"best": 1.0}),
                            ("random", {"best": math.nan}), ("near", {"pool_position": -1}),
                            ("near", {"smiles": ""})]:
            with self.subTest(group=group, edit=edit), tempfile.TemporaryDirectory() as tmp:
                path = Path(tmp)
                (path / "db.smi").write_text("C\n")
                q = queries()
                q[group][0].update(edit)
                (path / "queries.json").write_text(json.dumps(q))
                with self.assertRaises(ValueError):
                    b.dataset_inputs(path)


if __name__ == "__main__":
    unittest.main()
