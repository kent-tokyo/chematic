import pytest
import chematic


def test_pdb_coordinate_fields_refuse_overflow():
    valid = "1\nexample\nC 9999.999 -999.999 0\n"
    text = chematic.convert(valid, "xyz", "pdb", perceive_bonds=False)
    line = next(line for line in text.splitlines() if line.startswith("HETATM"))
    assert line[30:46] == "9999.999-999.999"
    for coordinate in ("10000.0", "-1000.0", "9999.9999"):
        xyz = f"1\nexample\nC {coordinate} 0 0\n"
        with pytest.raises(ValueError, match="coordinate.*PDB 8.3"):
            chematic.convert(xyz, "xyz", "pdb", perceive_bonds=False)

