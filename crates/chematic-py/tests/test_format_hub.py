"""Any-to-any conversion through the format hub (chematic.convert)."""
import pytest
import chematic

WATER = "3\nwater\nO 0.000 0.000 0.117\nH 0.000 0.757 -0.467\nH 0.000 -0.757 -0.467\n"


def test_formats_lists_open_babel_ids():
    ids = {f["id"] for f in chematic.formats()}
    assert {"xyz", "sdf", "mol2", "pdb", "g09", "orca", "tmol"} <= ids


def test_xyz_to_sdf_perceives_bonds():
    sdf = chematic.convert(WATER, "xyz", "sdf")
    [record] = chematic.read_structures(sdf, "sdf")
    assert record["atomic_numbers"] == [8, 1, 1]
    assert record["mol"].atom_count == 3
    assert record["title"] == "water"


def test_sdf_keeps_dative_bond_and_uses_v3000():
    sdf = chematic.convert("[NH3]->[Pt]", "smi", "sdf")
    assert "V3000" in sdf
    [record] = chematic.read_structures(sdf, "sdf")
    assert record["mol"].rdkit_smiles == "[NH3]->[Pt]"


def test_auto_detection_and_smiles():
    assert chematic.detect_format("w.xyz") == "xyz"
    assert chematic.convert(WATER, "auto", "can", file_name="w.xyz") == "O\twater\n"


def test_refusals_raise():
    with pytest.raises(ValueError):
        chematic.convert(WATER, "xyz", "orca")
    with pytest.raises(ValueError):
        chematic.convert("CCO\n", "smi", "xyz")
