import importlib.util
import json
import pathlib
import tempfile
import types
import unittest
from unittest.mock import patch

import numpy as np

path = pathlib.Path(__file__).resolve().parents[1] / "bench_search_scale.py"
spec = importlib.util.spec_from_file_location("bench_search_scale", path)
bench = importlib.util.module_from_spec(spec)
spec.loader.exec_module(bench)


class SearchScaleSafetyTests(unittest.TestCase):
    def test_peak_rss_normalizes_macos_bytes_to_kib(self):
        with patch.object(bench.resource, "getrusage", return_value=types.SimpleNamespace(ru_maxrss=4096)):
            with patch.object(bench.sys, "platform", "darwin"):
                self.assertEqual(bench.peak_rss_kib(), 4)
            with patch.object(bench.sys, "platform", "linux"):
                self.assertEqual(bench.peak_rss_kib(), 4096)

    def test_invalid_build_options_are_rejected_before_accessing_data(self):
        for args in [types.SimpleNamespace(arm="chematic", build_threads=0, portable=False),
                     types.SimpleNamespace(arm="fpsim2", build_threads=1, portable=True)]:
            with self.assertRaises(ValueError):
                bench.build(args)
        with self.assertRaises(ValueError):
            bench.worker(types.SimpleNamespace(arm="fpsim2", snapshot=pathlib.Path("unused")))

    def test_non_linux_cache_drop_does_not_invoke_sudo(self):
        with patch.object(bench.sys, "platform", "darwin"), patch.object(bench.subprocess, "run") as run:
            self.assertFalse(bench.drop_caches())
            run.assert_not_called()

    def test_exactness_reports_duplicate_and_out_of_range_ids(self):
        with tempfile.TemporaryDirectory() as directory:
            out = pathlib.Path(directory)
            (out / "ref").mkdir()
            np.save(out / "ref" / "pop.npy", np.array([1, 1], dtype=np.uint16))
            np.save(out / "ref" / "q0.npy", np.array([1, 0], dtype=np.uint16))
            (out / "ref" / "query_pop.json").write_text(json.dumps([1]))
            hits = {(0, threshold): [0, 0, -1, 2] for threshold in bench.THRESHOLDS}
            for result in bench.grade(out, [{}], 2, hits).values():
                self.assertEqual(result["missing"], 0)
                self.assertEqual(result["extra"], 0)
                self.assertEqual(result["duplicates"], 1)
                self.assertEqual(result["invalid_ids"], 2)
                self.assertEqual(result["queries_differing"], 1)


if __name__ == "__main__":
    unittest.main()
