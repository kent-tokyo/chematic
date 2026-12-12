"""Regression tests for the Open Babel comparison process."""

import subprocess
import unittest
from unittest.mock import patch

from scripts.validation.cif_molecules_compare import openbabel_set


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
