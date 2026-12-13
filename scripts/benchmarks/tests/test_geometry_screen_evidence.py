import importlib.util
import math
from pathlib import Path
import sys
from types import SimpleNamespace
from unittest.mock import patch

import pytest
from rdkit import Chem

folder = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(folder))
spec = importlib.util.spec_from_file_location("geometry_screen_evidence", folder / "bench_3d_geometry_screen.py")
screen = importlib.util.module_from_spec(spec)
spec.loader.exec_module(screen)


def good_result():
    return {"outcome": "ok", "ff": "MMFF94", "status": [0],
            "optimized": [[[0., 0., 0.], [1.54, 0., 0.]]]}


@pytest.mark.parametrize("change", [
    {"optimized": []},
    {"optimized": [[[0., 0., 0.]]]},
    {"optimized": [[[0., 0.], [1., 0., 0.]]]},
    {"optimized": [[[math.nan, 0., 0.], [1., 0., 0.]]]},
    {"optimized": [[[True, 0., 0.], [1., 0., 0.]]]},
    {"optimized": [[[0., 0., 0.], [1., 0., 0.]]] * 2},
    {"status": []},
    {"status": [0, 1]},
    {"status": [True]},
    {"status": [0.0]},
])
def test_success_must_have_complete_valid_worker_data(change):
    result = good_result()
    result.update(change)
    with pytest.raises(ValueError):
        screen.validate_success(result, 2, 1)


def test_bad_arm_does_not_prevent_other_arm_from_being_scored():
    mol = Chem.MolFromSmiles("CC")
    with patch.object(screen.bench, "run", side_effect=[RuntimeError("broken"), good_result()]), \
         patch.object(screen, "geometry", return_value=[{"stereo": {}, "close_heavy_pairs": []}]):
        first = screen.evaluate_arm("first", {"smiles": "CC"}, mol, 1, 10., 42)
        second = screen.evaluate_arm("second", {"smiles": "CC"}, mol, 1, 10., 42)
    assert first["outcome"] == "diagnostic_error"
    assert "broken" in first["error"]
    assert second["outcome"] == "ok"
    assert second["status"] == [0]
    assert second["converged"] == 1


def test_unknown_worker_outcome_is_not_treated_as_success():
    with patch.object(screen.bench, "run", return_value={"outcome": "mystery"}):
        result = screen.evaluate_arm("test", {"smiles": "CC"}, Chem.MolFromSmiles("CC"), 1, 10., 42)
    assert result["outcome"] == "diagnostic_error"


@pytest.mark.parametrize("threshold", [0, -1, math.nan, math.inf])
def test_invalid_clash_threshold_rejected(threshold):
    with pytest.raises(ValueError):
        screen.close_heavy_pairs(Chem.MolFromSmiles("CCCCC"), [[0., 0., 0.]] * 5, threshold)


def test_overflowing_clash_distance_is_rejected():
    mol = Chem.MolFromSmiles("CCCCC")
    coords = [[0., 0., 0.]] * 5
    coords[0] = [1e308, 0., 0.]
    coords[4] = [-1e308, 0., 0.]
    with pytest.raises(ValueError, match="non-finite"):
        screen.close_heavy_pairs(mol, coords)


@pytest.mark.parametrize("field,value", [(2, 1), (3, True), (5, 9)])
def test_graph_mismatch_checks_charge_aromaticity_and_degree(field, value):
    mol = Chem.MolFromSmiles("CC")
    atoms = [[a.GetSymbol(), a.GetAtomicNum(), a.GetFormalCharge(), a.GetIsAromatic(), 0,
              a.GetDegree(), a.IsInRing()] for a in mol.GetAtoms()]
    atoms[0][field] = value
    bonds = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx(), str(b.GetBondType()), b.GetIsAromatic())
             for b in mol.GetBonds()]
    mock = SimpleNamespace(from_smiles=lambda _: SimpleNamespace(atom_table=atoms, bond_table=bonds))
    with patch.dict(sys.modules, {"chematic": mock}):
        _, matches = screen.graph_matches("CC")
    assert not matches


def test_malformed_worker_metadata_is_isolated():
    mol = Chem.MolFromSmiles("CC")
    for result in [good_result() | {"ff": float("nan")},
                   {"outcome": "error", "error": ["not a string"]}]:
        with patch.object(screen.bench, "run", return_value=result):
            entry = screen.evaluate_arm("test", {"smiles": "CC"}, mol, 1, 10., 42)
        assert entry["outcome"] == "diagnostic_error"


def test_clash_cutoff_overflow_is_rejected():
    with pytest.raises(ValueError, match="non-finite"):
        screen.close_heavy_pairs(Chem.MolFromSmiles("CCCCC"), [[0., 0., 0.]] * 5, 1e308)
