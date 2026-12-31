"""Matching and summary of scripts/validation/nmr_frozen_eval.py."""
import sys
from collections import Counter
from pathlib import Path

import chematic

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "scripts/validation"))
from nmr_frozen_eval import match, summary  # noqa: E402

# Methanol with one hydrogen drawn on the carbon and one on the oxygen.
METHANOL = """
  test

  4  3  0  0  0  0            999 V2000
    0.0000    0.0000    0.0000 C   0  0
    1.0000    0.0000    0.0000 H   0  0
    0.0000    1.0000    0.0000 O   0  0
    0.0000    2.0000    0.0000 H   0  0
  1  2  1  0
  1  3  1  0
  3  4  1  0
M  END
"""


def test_shift_on_a_drawn_hydrogen_is_compared_with_its_carbon():
    mol = chematic.from_mol_block(METHANOL)
    estimate = chematic.predict_nmr_shifts(mol, "1H")["predictions"][0]["shift"]
    errors, missing = match(mol, "1H", {1: estimate + 0.5, 3: 4.0})
    assert [round(e, 6) for e in errors] == [0.5]
    assert missing == Counter(heteroatom_hydrogen=1)
    # A 13C shift is never taken from a neighbour.
    errors, missing = match(mol, "13C", {1: 50.0})
    assert errors == [] and missing == Counter(atom_not_reported=1)


def test_summary_puts_coverage_next_to_the_error():
    result = summary([0.3, 0.1, 0.2], Counter(heteroatom_hydrogen=1))
    assert (result["shifts"], result["matched"], result["coverage"]) == (4, 3, 0.75)
    assert result["matched_mae_ppm"] == 0.2
    assert result["unmatched_by_reason"] == {"heteroatom_hydrogen": 1}


def test_no_matched_prediction_gives_no_error_value():
    result = summary([], Counter(unseen_environment=5))
    assert result["shifts"] == 5 and result["coverage"] == 0.0
    assert result["matched_mae_ppm"] is None
    assert result["matched_median_ppm"] is None and result["matched_p90_ppm"] is None
    assert summary([], Counter())["coverage"] is None
