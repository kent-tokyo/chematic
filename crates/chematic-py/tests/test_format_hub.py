"""Any-to-any conversion through the format hub (chematic.convert)."""
import pytest
import chematic
from pathlib import Path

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


def test_sdf_to_sdf_retains_sgroups_and_duplicate_data_fields():
    root = Path(__file__).resolve().parents[3]
    mol = (root / "crates/chematic-mol/tests/fixtures/annotated/sgroups_v2000.mol").read_text(encoding="utf-8")
    source = mol + "> <note>\nfirst\n\n> <note>\nsecond\n\n$$$$\n"
    assert chematic.convert(source, "sdf", "sdf") == source


def test_auto_detection_and_smiles():
    assert chematic.detect_format("w.xyz") == "xyz"
    assert chematic.convert(WATER, "auto", "can", file_name="w.xyz") == "O\twater\n"


def test_refusals_raise():
    with pytest.raises(ValueError):
        chematic.convert(WATER, "xyz", "orca")
    with pytest.raises(ValueError):
        chematic.convert("CCO\n", "smi", "xyz")
