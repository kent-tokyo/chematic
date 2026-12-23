"""Tests for the benchmark record index checker."""

import contextlib
import importlib.util
import io
import tempfile
import unittest
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[1] / "checks" / "check_benchmark_index.py"
SPEC = importlib.util.spec_from_file_location("check_benchmark_index", SCRIPT)
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


class BenchmarkIndexTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.write("README.md", "# Records\n")
        self.write("archive-index.md", "# Inventory\n")

    def write(self, name, text):
        path = self.root / "benchmarks" / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text, encoding="utf-8")

    def run_check(self, *arguments):
        output = io.StringIO()
        with contextlib.redirect_stdout(output), contextlib.redirect_stderr(output):
            code = MODULE.main(list(arguments), self.root)
        return code, output.getvalue()

    def test_unindexed_directory_fails_until_it_has_a_row(self):
        self.write("2026-01-02-example/README.md", "# Example\n")
        code, output = self.run_check()
        self.assertEqual(code, 1)
        self.assertIn("2026-01-02-example", output)
        self.write(
            "entries/2026-01-02-example.md",
            "- [Example](../2026-01-02-example/README.md)\n",
        )
        self.assertEqual(self.run_check()[0], 0)

    def test_write_rebuilds_the_inventory_and_clears_rows(self):
        self.write("2026-01-02-example.md", "# 2026-01-02: Example (2026-01-02)\n")
        self.write("entries/2026-01-02-example.md", "- [E](../2026-01-02-example.md)\n")
        self.write("entries/README.md", "# Rows\n")
        self.assertEqual(self.run_check("--write")[0], 0)
        inventory = self.root / "benchmarks" / "archive-index.md"
        self.assertIn(
            "- 2026-01-02: [Example](2026-01-02-example.md)\n",
            inventory.read_text(encoding="utf-8"),
        )
        self.assertFalse((inventory.parent / "entries/2026-01-02-example.md").exists())
        self.assertTrue((inventory.parent / "entries/README.md").exists())

    def test_write_keeps_a_full_record_placed_in_entries(self):
        self.write("entries/2026-01-02-example.md", "# Full record\n")
        self.assertEqual(self.run_check("--write")[0], 1)
        self.assertTrue(
            (self.root / "benchmarks/entries/2026-01-02-example.md").exists()
        )

    def test_unnamed_data_and_broken_links_fail(self):
        self.write("2026-01-02-raw.json", "{}\n")
        self.write("README.md", "[missing](missing.md)\n")
        code, output = self.run_check()
        self.assertEqual(code, 1)
        self.assertIn("2026-01-02-raw.json", output)
        self.assertIn("broken local link: missing.md", output)


if __name__ == "__main__":
    unittest.main()
