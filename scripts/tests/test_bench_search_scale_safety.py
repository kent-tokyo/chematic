"""Protect existing benchmark inputs and results from accidental truncation."""
import tempfile
from unittest.mock import patch
import unittest
from pathlib import Path
from types import SimpleNamespace

from scripts.benchmarks.bench_search_scale import prepare, preflight


class PrepareSafetyTests(unittest.TestCase):
    def test_existing_output_is_never_overwritten(self):
        for name in ("db.smi", "fps.bin", "queries.json"):
            for omit in (False, True):
                with self.subTest(name=name, omit=omit), tempfile.TemporaryDirectory() as temp:
                    directory = Path(temp)
                    existing = directory / name
                    existing.write_bytes(b"keep existing evidence")
                    args = SimpleNamespace(rows=1, queries=2, query_stride=1,
                                           out=directory, omit_fingerprints=omit)
                    with self.assertRaises(FileExistsError):
                        prepare(args)
                    self.assertEqual(existing.read_bytes(), b"keep existing evidence")
                    self.assertEqual(sorted(p.name for p in directory.iterdir()), [name])


    def test_insufficient_space_fails_before_writing(self):
        with tempfile.TemporaryDirectory() as temp:
            directory = Path(temp)
            args = SimpleNamespace(rows=100, queries=2, query_stride=1,
                                   out=directory, omit_fingerprints=False, reserve_gib=2)
            with patch("scripts.benchmarks.bench_search_scale.shutil.disk_usage") as usage:
                usage.return_value = SimpleNamespace(free=2 * 1024**3)
                with self.assertRaisesRegex(RuntimeError, "insufficient disk space"):
                    prepare(args)
            self.assertEqual(list(directory.iterdir()), [])


class PreflightTests(unittest.TestCase):
    def test_budget_includes_reserve_and_does_not_write(self):
        with tempfile.TemporaryDirectory() as temp:
            directory = Path(temp)
            args = SimpleNamespace(out=directory, required_gib=4, reserve_gib=2)
            with patch("scripts.benchmarks.bench_search_scale.shutil.disk_usage") as usage:
                usage.return_value = SimpleNamespace(free=5 * 1024**3)
                with self.assertRaises(RuntimeError):
                    preflight(args)
                usage.return_value = SimpleNamespace(free=6 * 1024**3)
                preflight(args)
            self.assertEqual(list(directory.iterdir()), [])


if __name__ == "__main__":
    unittest.main()
