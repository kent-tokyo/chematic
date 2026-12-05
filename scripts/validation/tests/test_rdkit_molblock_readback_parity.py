"""Regression tests for readback residual classification."""
import importlib.util
from pathlib import Path

from rdkit import Chem

PATH = Path(__file__).resolve().parents[1] / "rdkit_molblock_readback_parity.py"
spec = importlib.util.spec_from_file_location("readback_parity", PATH)
probe = importlib.util.module_from_spec(spec)
spec.loader.exec_module(probe)


def mol(smiles):
    result = Chem.MolFromSmiles(smiles)
    assert result is not None
    return result


def test_isotope_loss_is_not_stereo_only():
    assert probe.classify(mol("[13CH3]CO"), mol("CCO")) == "atom_properties_or_bond_order"


def test_chirality_loss_is_stereo_only():
    assert probe.classify(mol("C[C@H](O)F"), mol("CC(O)F")) == "stereo_only"


def test_connectivity_change_is_not_stereo_only():
    assert probe.classify(mol("CCO"), mol("COC")) == "connectivity_or_atom_identity"


def test_three_way_comparison_exposes_oracle_stereo_loss():
    original = mol("F/C=C/F")
    oracle_readback = mol("FC=CF")
    candidate_readback = mol("F/C=C/F")
    assert probe.compare_to_input(original, oracle_readback, candidate_readback) == (False, True)


def test_three_way_comparison_exposes_common_loss():
    original = mol("[13CH3]CO")
    lost = mol("CCO")
    assert probe.compare_to_input(original, lost, lost) == (False, False)
