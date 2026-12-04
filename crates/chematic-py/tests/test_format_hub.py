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


def test_auto_detection_and_smiles():
    assert chematic.detect_format("w.xyz") == "xyz"
    assert chematic.convert(WATER, "auto", "can", file_name="w.xyz") == "O\twater\n"


def test_refusals_raise():
    with pytest.raises(ValueError):
        chematic.convert(WATER, "xyz", "orca")
    with pytest.raises(ValueError):
        chematic.convert("CCO\n", "smi", "xyz")


# The borderline distance deliberately lies between the two tested cutoffs.
BORDERLINE = "2\nborderline\nC 0 0 0\nC 1.90 0 0\n"


def test_bond_tolerance_controls_coordinate_inference():
    default = chematic.convert(BORDERLINE, "xyz", "sdf")
    assert default == chematic.convert(BORDERLINE, "xyz", "sdf", bond_tolerance=None)
    assert default == chematic.convert(BORDERLINE, "xyz", "sdf", bond_tolerance=0.4)
    narrow = chematic.convert(BORDERLINE, "xyz", "sdf", bond_tolerance=0.35)
    assert len(chematic.read_structures(default, "sdf")[0]["mol"].bond_table) == 1
    assert len(chematic.read_structures(narrow, "sdf")[0]["mol"].bond_table) == 0
    assert (
        len(
            chematic.read_structures(BORDERLINE, "xyz", bond_tolerance=0.4)[0][
                "mol"
            ].bond_table
        )
        == 1
    )
    assert (
        len(
            chematic.read_structures(BORDERLINE, "xyz", bond_tolerance=0.35)[0][
                "mol"
            ].bond_table
        )
        == 0
    )
    assert (
        len(
            chematic.read_structures(BORDERLINE, "xyz", bond_tolerance=-0.1)[0][
                "mol"
            ].bond_table
        )
        == 0
    )
    assert chematic.convert(
        BORDERLINE, "xyz", "sdf", perceive_bonds=False, bond_tolerance=0.4
    ) == chematic.convert(
        BORDERLINE, "xyz", "sdf", perceive_bonds=False, bond_tolerance=0.35
    )
    assert chematic.convert(
        "CC\n", "smi", "sdf", bond_tolerance=0.35
    ) == chematic.convert("CC\n", "smi", "sdf")


@pytest.mark.parametrize("bad", [float("nan"), float("inf"), float("-inf")])
def test_bond_tolerance_rejects_nonfinite_values(bad):
    with pytest.raises(ValueError, match="bond_tolerance must be finite"):
        chematic.convert(BORDERLINE, "xyz", "sdf", bond_tolerance=bad)
    with pytest.raises(ValueError, match="bond_tolerance must be finite"):
        chematic.read_structures(BORDERLINE, "xyz", bond_tolerance=bad)
