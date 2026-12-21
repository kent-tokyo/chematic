import contextlib
import io
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import bounded_cipvs_3d
import compare_cipvs_3d
import probe_cipvs
import runner
import sample_cipvs_3d
from referee import cipvs


class BoundedCipvsTests(unittest.TestCase):
    def test_probe_full_matrix_keeps_the_default_narrow_mode(self):
        class Truth:
            coords = []

        class Adapter:
            version = "test"

        for extra, expected in (([], 4), (["--all-paths"], 24)):
            output = io.StringIO()
            args = ["probe", "unused", "--ids", "VS001", *extra]
            with (patch.object(sys, "argv", args),
                  patch.object(probe_cipvs.cipvs, "load", return_value=[("VS001", Truth(), {})]),
                  patch.object(probe_cipvs.adapters, "ChematicAdapter", return_value=Adapter()),
                  patch.object(probe_cipvs.runner, "make_inputs", return_value=({"orig": {}, "perm": {}}, [])),
                  patch.object(probe_cipvs.runner, "grade_path", return_value={"outcome": "correct"}),
                  contextlib.redirect_stdout(output)):
                probe_cipvs.main()
            rows = [json.loads(line) for line in output.getvalue().splitlines()]
            self.assertEqual(len(rows), expected)
            self.assertEqual(len({(row["order"], row["path"]) for row in rows}), expected)

    def test_conversion_timeouts_are_not_reported_as_failures(self):
        class Adapter:
            def __init__(self, error):
                self.error = error

            def convert(self, src, data, dst):
                raise self.error

        for error in (TimeoutError("deadline"), subprocess.TimeoutExpired("probe", 1)):
            self.assertEqual(runner.grade_path(Adapter(error), None, {"mol3d": "x"}, "mol3d", "smi"),
                             {"outcome": "timeout"})
        result = runner.grade_path(Adapter(ValueError("bad input")), None, {"mol3d": "x"}, "mol3d", "smi")
        self.assertEqual(result["outcome"], "failed")
        self.assertIn("bad input", result["error"])

    def test_native_adapter_runs_only_the_supported_conversion(self):
        # Use the running Python executable so this contract also runs on
        # platforms without POSIX /bin/cat or /usr/bin/false.
        adapter = sample_cipvs_3d.NativeMolAdapter(sys.executable)
        self.assertEqual(adapter.convert("mol", "print('C')\n", "smi"), "C")
        with self.assertRaises(ValueError):
            adapter.convert("smi", "C", "mol")
        with self.assertRaises(subprocess.CalledProcessError):
            adapter.convert("mol", "raise SystemExit(1)\n", "smi")

    def test_direct_case_uses_same_parser_and_rejects_invalid_indices(self):
        records = [(["C", "VS001"], "2d", "3d")]
        with patch.object(cipvs, "_records", return_value=records), patch.object(cipvs, "_case", return_value=("VS001", None, {"excluded": "example"})) as case:
            self.assertEqual(cipvs.load_case("suite", 0), list(cipvs.load("suite"))[0])
            self.assertEqual(case.call_count, 2)
            with self.assertRaises(IndexError):
                cipvs.load_case("suite", -1)
            with self.assertRaises(IndexError):
                cipvs.load_case("suite", 1)

    def test_timeout_is_reported_for_both_atom_orders(self):
        records = [(["C", "VS001"], "2d", "3d")]
        output = io.StringIO()
        with patch.object(cipvs, "_records", return_value=records), patch.object(subprocess, "run", side_effect=subprocess.TimeoutExpired("worker", 1)), patch.object(sys, "argv", ["bounded", "suite", "--timeout", "1"]), contextlib.redirect_stdout(output):
            bounded_cipvs_3d.main()
        rows = [json.loads(line) for line in output.getvalue().splitlines()]
        self.assertEqual([(r["order"], r["outcome"]) for r in rows], [("orig", "timeout"), ("perm", "timeout")])

    def test_comparison_excludes_timeouts_from_transitions(self):
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp) / "base.jsonl"
            other = Path(tmp) / "other.jsonl"
            def row(order, outcome):
                return json.dumps({"id": "VS001", "order": order, "path": "mol3d->smi", "outcome": outcome})
            base.write_text(row("orig", "timeout") + "\n" + row("perm", "stereo_loss") + "\n")
            other.write_text(row("orig", "correct") + "\n" + row("perm", "correct") + "\n")
            output = io.StringIO()
            with patch.object(sys, "argv", ["compare", str(base), str(other)]), contextlib.redirect_stdout(output):
                compare_cipvs_3d.main()
            result = json.loads(output.getvalue())
            self.assertEqual(result["compared"], 1)
            self.assertEqual(result["incomparable"], 1)
            self.assertEqual(result["transitions"], {"stereo_loss -> correct": 1})
            self.assertEqual([c["order"] for c in result["changes"]], ["perm"])


if __name__ == "__main__":
    unittest.main()
