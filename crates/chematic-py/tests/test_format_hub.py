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


def test_pdb_formal_charges_survive_hub_conversion():
    pdb = (
        "HETATM   10  CA  SO4 A   1       0.000   0.000   0.000  1.00  0.00           S  \n"
        "HETATM   20  CA  SO4 A   1       1.400   0.000   0.000  1.00  0.00           O1-\n"
        "HETATM   30  CA  SO4 A   1      -1.400   0.000   0.000  1.00  0.00           O1-\n"
        "END\n"
    )
    for perceive in (False, True):
        [source] = chematic.read_structures(pdb, "pdb", perceive_bonds=perceive)
        assert source["formal_charges"] == [None, -1, -1]
        assert [atom[2] for atom in source["mol"].atom_table][1:] == [-1, -1]
        sdf = chematic.convert(pdb, "pdb", "sdf", perceive_bonds=perceive)
        [result] = chematic.read_structures(sdf, "sdf")
        assert [atom[2] for atom in result["mol"].atom_table][1:] == [-1, -1]
    with pytest.raises(ValueError):
        chematic.read_structures(pdb.replace(" O1-", " O+1", 1), "pdb")


def test_pdb_explicit_connectivity_hub():
    from pathlib import Path
    source = (Path(__file__).resolve().parents[3] / "validation/rdkit_issues/pdb-conect/sulfur.pdb").read_text(encoding="utf-8")
    [frame] = chematic.read_structures(source, "pdb", pdb_explicit_connectivity=True)
    assert len(frame["mol"].bond_table) == 4
    assert frame["formal_charges"][3:5] == [-1, -1]
    sdf = chematic.convert(source, "pdb", "sdf", pdb_explicit_connectivity=True)
    [result] = chematic.read_structures(sdf, "sdf")
    assert len(result["mol"].bond_table) == 4
    assert all(5 not in edge[:2] for edge in result["mol"].bond_table)
    assert [a[2] for a in result["mol"].atom_table][3:5] == [-1, -1]
    with pytest.raises(ValueError):
        chematic.convert(WATER, "xyz", "sdf", pdb_explicit_connectivity=True)
    with pytest.raises(ValueError):
        chematic.read_structures(source.replace("CONECT   50   10", "CONECT   50  999"), "pdb", pdb_explicit_connectivity=True)
