"""chematic.cif_molecules: complete molecules from crystal CIFs."""

import pytest

import chematic

CELL = (
    "data_t\n_cell_length_a 7 _cell_length_b 7 _cell_length_c 7\n"
    "_cell_angle_alpha 90 _cell_angle_beta 90 _cell_angle_gamma 90\n"
)
SITES = (
    "loop_ _atom_site_label _atom_site_type_symbol "
    "_atom_site_fract_x _atom_site_fract_y _atom_site_fract_z\n"
)


def test_inversion_centre_completes_molecule():
    text = CELL + "loop_ _symmetry_equiv_pos_as_xyz 'x,y,z' '-x,-y,-z'\n" + SITES + "O1 O 0.1 0 0\n"
    result = chematic.cif_molecules(text)
    assert result.cell_atom_count == 2
    assert result.symmetry_operation_count == 2
    [m] = result.molecules
    assert m.copies_in_cell == 1
    assert m.source_labels == ["O1", "O1"]
    assert m.mol.atom_count == 2
    assert len(m.coordinates) == 2
    assert "CrystalMolecule" in repr(m)
    assert "CifMoleculeSet" in repr(result)


def test_extended_component_and_ions():
    text = CELL.replace("_cell_length_a 7", "_cell_length_a 1.5") + SITES + "C1 C 0 0 0\n"
    result = chematic.cif_molecules(text)
    [chain] = result.extended
    assert chain.dimensionality == 1
    assert chain.source_labels == ["C1"]
    assert "CrystalExtendedComponent" in repr(chain)
    assert result.molecules == []
    [ion] = chematic.cif_molecules(CELL + SITES + "Cl1 Cl 0 0.5 0.5\n").molecules
    assert ion.mol.smiles == "[Cl-]"


def test_disorder_policy_and_errors():
    text = CELL + (
        "loop_ _atom_site_label _atom_site_type_symbol _atom_site_fract_x "
        "_atom_site_fract_y _atom_site_fract_z _atom_site_occupancy "
        "_atom_site_disorder_assembly _atom_site_disorder_group\n"
        "O1 O 0.5 0.5 0.5 1 . .\nO2A O 0.6 0.5 0.5 0.7 A 1\nO2B O 0.5 0.6 0.5 0.3 A 2\n"
    )
    assert chematic.cif_molecules(text).dropped_disorder_labels == ["O2B"]
    assert chematic.cif_molecules(text, disorder="all").dropped_disorder_labels == []
    assert not chematic.cif_molecules(text).has_special_position_disorder
    with pytest.raises(ValueError, match="disorder"):
        chematic.cif_molecules(text, disorder="minor")
    with pytest.raises(ValueError, match="bond_tolerance"):
        chematic.cif_molecules(text, bond_tolerance=-1)
    name_only = CELL + "_symmetry_space_group_name_H-M 'P 21/c'\n" + SITES + "C1 C 0 0 0\n"
    with pytest.raises(ValueError, match="symmetry operations"):
        chematic.cif_molecules(name_only, space_group_table=False)
    with pytest.raises(ValueError, match="F d -3 m:1"):
        chematic.cif_molecules(name_only.replace("P 21/c", "F d -3 m"))


def test_declared_space_group_is_applied():
    explicit = (
        CELL
        + "loop_ _symmetry_equiv_pos_as_xyz 'x,y,z' '-x,y+1/2,-z+1/2' '-x,-y,-z' 'x,-y+1/2,z+1/2'\n"
        + SITES
        + "O1 O 0.1 0 0\n"
    )
    named = CELL + "_symmetry_space_group_name_H-M 'P 21/c'\n" + SITES + "O1 O 0.1 0 0\n"
    a = chematic.cif_molecules(explicit)
    b = chematic.cif_molecules(named)
    assert b.symmetry_operation_count == 4
    assert (a.cell_atom_count, len(a.molecules)) == (b.cell_atom_count, len(b.molecules))


def test_space_group_lookup():
    sg = chematic.space_group("P2(1)/c")
    assert sg["number"] == 14
    assert sg["hall"] == "-P 2ybc"
    assert sg["xhm"] == "P 1 21/c 1"
    assert sg["operations"] == ["x,y,z", "-x,y+1/2,-z+1/2", "-x,-y,-z", "x,-y+1/2,z+1/2"]
    assert chematic.space_group(number=225)["hm"] == "F m -3 m"
    assert len(chematic.space_group(hall="-P 2ybc")["operations"]) == 4
    unlisted = chematic.space_group(hall="P 2 (0 0 1)")
    assert unlisted["number"] is None and len(unlisted["operations"]) == 2
    with pytest.raises(ValueError, match="R -3:H"):
        chematic.space_group("R -3")
    with pytest.raises(ValueError, match="exactly one"):
        chematic.space_group("P 1", number=1)
    with pytest.raises(ValueError, match="Hall"):
        chematic.space_group(hall="Q 2")
