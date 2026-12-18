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

class StreamingRefereeTests(unittest.TestCase):
    def test_prepare_can_omit_fingerprint_matrix_without_changing_dataset(self):
        import subprocess
        import sys
        with tempfile.TemporaryDirectory() as root:
            root = pathlib.Path(root)
            source = root / "source.smi"
            source.write_text("\n".join(["CCO", "C", "O", "CCN"] * 10) + "\n")
            outputs = [root / "dense", root / "stream"]
            for out, omit in zip(outputs, (False, True)):
                command = [sys.executable, str(path), "prepare", "--smiles", str(source),
                           "--rows", "10", "--queries", "2", "--query-start-line", "20",
                           "--query-stride", "1", "--workers", "1", "--out", str(out)]
                if omit:
                    command.append("--omit-fingerprints")
                subprocess.run(command, check=True, capture_output=True, text=True)
            self.assertEqual((outputs[0] / "db.smi").read_bytes(), (outputs[1] / "db.smi").read_bytes())
            dense = json.loads((outputs[0] / "queries.json").read_text())
            stream = json.loads((outputs[1] / "queries.json").read_text())
            self.assertEqual(dense["queries"], stream["queries"])
            self.assertEqual(dense["meta"]["db_sha256"], stream["meta"]["db_sha256"])
            self.assertTrue((outputs[0] / "fps.bin").exists())
            self.assertFalse((outputs[1] / "fps.bin").exists())

    def test_streamed_reference_matches_matrix_reference_and_is_atomic(self):
        import contextlib
        import io
        import shutil
        smiles = ['CCO', 'C', 'O', 'c1ccccc1', 'CCN', 'N'] * 5
        queries = [{'smiles': 'CCO'}, {'smiles': 'N'}]
        with tempfile.TemporaryDirectory() as root:
            root = pathlib.Path(root)
            dense = root / 'dense'
            stream = root / 'stream'
            dense.mkdir()
            stream.mkdir()
            meta = {'db_rows': len(smiles)}
            data = json.dumps({'queries': queries, 'meta': meta})
            for directory in (dense, stream):
                (directory / 'queries.json').write_text(data)
                (directory / 'db.smi').write_text('\n'.join(smiles) + '\n')
            (dense / 'fps.bin').write_bytes(b''.join(bench.rdkit_fp_bytes(smiles)))
            with contextlib.redirect_stdout(io.StringIO()):
                bench.referee(types.SimpleNamespace(out=dense))
                bench.referee_stream(types.SimpleNamespace(out=stream, chunk_size=7))
            for name in ['pop.npy', 'q0.npy', 'q1.npy']:
                np.testing.assert_array_equal(np.load(dense / 'ref' / name), np.load(stream / 'ref' / name))
            for name in ['query_pop.json', 'hit_counts.json']:
                self.assertEqual(json.loads((dense / 'ref' / name).read_text()),
                                 json.loads((stream / 'ref' / name).read_text()))
            with self.assertRaises(FileExistsError):
                bench.referee_stream(types.SimpleNamespace(out=stream, chunk_size=7))
            shutil.rmtree(stream / 'ref')
            (stream / 'db.smi').write_text('invalid[[' + '\n')
            with self.assertRaises(ValueError):
                bench.referee_stream(types.SimpleNamespace(out=stream, chunk_size=7))
            self.assertFalse((stream / 'ref').exists())
