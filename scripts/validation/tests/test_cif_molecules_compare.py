"""Regression tests for the Open Babel comparison process."""

import contextlib
import io
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

from scripts.validation.cif_molecules_compare import main, openbabel_set


class OpenBabelProcessTests(unittest.TestCase):
    def test_nonzero_exit_is_a_failure_even_with_partial_smiles(self):
        failed = subprocess.CompletedProcess(["obabel"], 1, stdout="CC\n", stderr="error")
        with patch("scripts.validation.cif_molecules_compare.subprocess.run", return_value=failed):
            assert openbabel_set("obabel", "sample.cif") is None


    def test_successful_output_is_still_read(self):
        success = subprocess.CompletedProcess(["obabel"], 0, stdout="CC.O\tsample\n", stderr="")
        with patch("scripts.validation.cif_molecules_compare.subprocess.run", return_value=success):
            assert openbabel_set("obabel", "sample.cif") == {"CC", "O"}


    def test_timeout_is_reported_as_failure(self):
        with patch(
            "scripts.validation.cif_molecules_compare.subprocess.run",
            side_effect=subprocess.TimeoutExpired("obabel", 60),
        ):
            assert openbabel_set("obabel", "sample.cif") is None


class ValidityAccountingTests(unittest.TestCase):
    def test_empty_valid_and_invalid_files_are_counted_separately(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            cif = root / "input.cif"
            cif.write_text("data_example\n")
            rows = [
                {"file": str(cif), "extended": True, "molecules": []},
                {"file": str(cif), "extended": False, "molecules": [{"elements": {"C": 1}, "smiles": "C"}]},
                {"file": str(cif), "extended": False, "molecules": [{"elements": {"C": 1}, "smiles": "not-smiles"}]},
                {"file": str(cif), "error": "parser failure"},
            ]
            dump, output = root / "dump.jsonl", root / "out.json"
            dump.write_text("".join(json.dumps(row) + "\n" for row in rows))
            with patch.object(sys, "argv", ["compare", str(dump), "--out", str(output)]), contextlib.redirect_stdout(io.StringIO()):
                main()
            result = json.loads(output.read_text())
            stats = result["summary"]
            self.assertEqual(stats["read"], 3)
            self.assertEqual(stats["error"], 1)
            self.assertEqual(stats["rdkit_valid"], 2)
            self.assertEqual(stats["rdkit_invalid"], 1)
            self.assertEqual(stats["rdkit_empty"], 1)
            self.assertEqual(stats["rdkit_nonempty_valid"], 1)
            self.assertEqual(stats["rdkit_nonempty_invalid"], 1)
            self.assertTrue(result["files"][0]["rdkit_empty"])
            self.assertEqual(stats['moiety_unchecked_extended'], 1)
            self.assertEqual(stats['moiety_unchecked_no_formula'], 2)
            self.assertEqual(result['files'][0]['source_path'], str(cif))

    def test_output_does_not_overwrite_dump_or_cif(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            cif, dump = root / 'in.cif', root / 'dump.jsonl'
            cif.write_text('data_example\n')
            dump.write_text(json.dumps({'file': str(cif), 'extended': [], 'molecules': []}) + '\n')
            for source in (cif, dump):
                for kind in ('same', 'hardlink', 'symlink'):
                    output = root / f'{source.name}-{kind}'
                    if kind == 'same':
                        output = source
                    elif kind == 'hardlink':
                        os.link(source, output)
                    else:
                        output.symlink_to(source)
                    before = source.read_bytes()
                    with patch.object(sys, 'argv', ['compare', str(dump), '--out', str(output)]):
                        with self.assertRaises(SystemExit):
                            main()
                    self.assertEqual(source.read_bytes(), before)

    def test_empty_dump_is_not_a_successful_comparison(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            dump, output = root / 'dump.jsonl', root / 'out.json'
            dump.write_text('')
            with patch.object(sys, 'argv', ['compare', str(dump), '--out', str(output)]):
                with self.assertRaises(SystemExit):
                    main()
            self.assertFalse(output.exists())
