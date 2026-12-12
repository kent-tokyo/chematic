"""Input accounting for the distributed MOL2 comparison."""

import sys
from unittest.mock import patch

import pytest

from scripts.validation import distributed_mol2_checked_parity as comparison


def test_empty_range_is_rejected(tmp_path):
    path = tmp_path / "input.smi"
    path.write_text("CC\n")
    argv = ["parity", "--smi", str(path), "--start", "1", "--cli", "cli",
            "--wasm-pkg", "wasm", "--output", str(tmp_path / "out.json")]
    with patch.object(sys, "argv", argv), pytest.raises(ValueError, match="no SMILES"):
        comparison.main()


@pytest.mark.parametrize("count", [0, 1, 3])
def test_wasm_result_count_must_match_input(tmp_path, count):
    path = tmp_path / "input.smi"
    path.write_text("CC\nO\n")
    argv = ["parity", "--smi", str(path), "--cli", "cli",
            "--wasm-pkg", "wasm", "--output", str(tmp_path / "out.json")]
    with patch.object(sys, "argv", argv), patch.object(comparison, "via_wasm", return_value=[{}] * count):
        with pytest.raises(RuntimeError, match=f"expected 2 WASM results, got {count}"):
            comparison.main()
