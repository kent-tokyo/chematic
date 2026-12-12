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


MOL2 = """@<TRIPOS>MOLECULE
example
1 0 0 0 0
SMALL
USER_CHARGES
@<TRIPOS>ATOM
1 C1 0.0000 1.0000 2.0000 C.3 1 UNL1 -0.5000
@<TRIPOS>BOND
"""
MOL = """example
  chematic

  1  0  0  0  0  0  0  0  0  0999 V2000
    0.0000    1.0000    2.0000 C   0  0  0  0  0  0  0  0  0  0  0
M  END
$$$$
"""


def test_mol2_only_coordinates_may_differ():
    assert comparison.text_deviation(MOL2, MOL2.replace("1.0000", "1.2500")) == 0.25
    assert comparison.text_deviation(MOL2, MOL2.replace("-0.5000", "-0.6000")) is None
    assert comparison.text_deviation(MOL2, MOL2.replace("C.3", "C.2")) is None
    assert comparison.text_deviation(MOL2, MOL2.replace("1.0000", "1.e999")) is None


def test_mol_v2000_only_coordinates_may_differ():
    assert comparison.text_deviation(MOL, MOL.replace("    1.0000", "    1.2500")) == 0.25
    assert comparison.text_deviation(MOL, MOL.replace(" C   0", " N   0")) is None
    assert comparison.text_deviation(MOL, MOL.replace("M  END", "M  CHG  1   1   1\nM  END")) is None


def test_top_level_and_record_texts_check_non_coordinate_changes():
    result = {"text": MOL2, "records": [{"format": "mol2", "text": MOL2}]}
    changed = {"text": MOL2.replace("-0.5000", "-0.6000"), "records": [{"format": "mol2", "text": MOL2.replace("-0.5000", "-0.6000")} ]}
    assert comparison.deviation(result, changed) is None
