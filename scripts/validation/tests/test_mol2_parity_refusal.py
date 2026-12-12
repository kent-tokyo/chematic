"""Refusals are not successful MOL2 conversions."""

import json
import sys
from unittest.mock import patch

from scripts.validation import distributed_mol2_checked_parity as comparison


def test_shared_refusal_does_not_pass_without_a_success(tmp_path):
    path = tmp_path / "input.smi"
    output = tmp_path / "out.json"
    path.write_text("C\n")
    argv = ["parity", "--smi", str(path), "--cli", "cli",
            "--wasm-pkg", "wasm", "--output", str(output)]
    refusal = {"error": "refused"}
    with (
        patch.object(sys, "argv", argv),
        patch.object(comparison, "via_wasm", return_value=[refusal]),
        patch.object(comparison, "via_python", return_value=refusal),
        patch.object(comparison, "via_cli", return_value=refusal),
    ):
        assert comparison.main() == 1
    summary = json.loads(output.read_text())["summary"]
    assert summary["successful"] == 0
    assert summary["shared_refusals"] == 1
    assert summary["surfaces_identical_text"] == 0
