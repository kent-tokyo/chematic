"""Reaction drawing options and template-matched 2D layouts."""

import math

import pytest

import chematic

MAPPED = (
    "[CH3:1][C:2](=[O:3])[OH:4].[OH:5][CH2:6][CH3:7]>[H+]>"
    "[CH3:1][C:2](=[O:3])[O:5][CH2:6][CH3:7].[OH2:4]"
)


def test_agents_are_drawn_by_default_and_can_be_hidden():
    svg = chematic.reaction_svg(MAPPED)
    assert svg.count('class="reaction-agent"') == 1
    assert "reaction-agent" not in chematic.reaction_svg(MAPPED, show_agents=False)


def test_atom_maps_and_highlights():
    svg = chematic.reaction_svg(
        MAPPED,
        show_atom_maps=True,
        highlight_by_reactant=True,
        reactant_colors=["#123456", "#654321"],
        highlight_reaction_center=True,
        reaction_center_color="#ABCDEF",
    )
    assert svg.count('class="atom-map"') == 14
    assert "#123456" in svg and "#654321" in svg and "#ABCDEF" in svg
    plain = chematic.reaction_svg(MAPPED)
    assert "atom-map" not in plain and "#FF4D4D" not in plain


def test_theme_options_and_alignment_switch():
    dark = chematic.reaction_svg(MAPPED, dark=True, background="transparent", kekulize=True)
    assert 'stroke="white"' in dark
    rxn = "[CH3:1][CH2:2][CH2:3][CH2:4][C:5](=[O:6])[OH:7]>>[NH2:8][C:5](=[O:6])[CH2:4][CH2:3][CH2:2][CH3:1]"
    assert chematic.reaction_svg(rxn) != chematic.reaction_svg(rxn, align_products=False)
    with pytest.raises(ValueError):
        chematic.reaction_svg("not a reaction")


def _xy(data):
    return [(a["x"], a["y"]) for a in data["atoms"]]


def test_depict_data_matching_holds_the_reference_atoms():
    core = chematic.from_smiles("c1ccc2[nH]ccc2c1")
    ref = _xy(core.depict_data())
    mol = chematic.from_smiles("CCc1c[nH]c2ccccc12")
    data = mol.depict_data_matching(core)
    match = mol.find_matches("c1ccc2[nH]ccc2c1")
    assert match
    xy = _xy(data)
    # Every core atom lands on a reference position.
    for i in match[0]:
        assert min(math.dist(xy[i], p) for p in ref) < 1e-6
    # Explicit map, same answer for the matched atoms.
    pairs = [(0, 6), (1, 7)]
    with pytest.raises(ValueError):
        mol.depict_data_matching(core, atom_map=pairs)  # ring only partly held
    with pytest.raises(ValueError):
        mol.depict_data_matching(core, atom_map=[(99, 0)])
    with pytest.raises(ValueError):
        mol.depict_data_matching(chematic.from_smiles("c1ccncc1"))


def test_depict_data_matching_draws_wedges_on_new_coordinates():
    ref = chematic.from_smiles("CCCC(=O)O")
    mol = chematic.from_smiles("N[C@@H](CCC(=O)O)C")
    pairs = [(1, 2), (2, 3), (3, 4), (4, 5), (5, 6)]
    data = mol.depict_data_matching(ref, atom_map=pairs)
    kinds = [b["kind"] for b in data["bonds"]]
    assert "Up" in kinds or "Down" in kinds
    xy = _xy(data)
    ref_xy = _xy(ref.depict_data())
    for r, t in pairs:
        assert math.dist(xy[t], ref_xy[r]) < 1e-6


def test_reaction_coords_put_kept_atoms_where_the_reactant_has_them():
    c = chematic.reaction_coords(MAPPED)
    assert [len(c[k]) for k in ("reactants", "agents", "products")] == [2, 1, 2]
    acid, ester = c["reactants"][0], c["products"][0]
    for i in range(3):
        assert math.dist(acid[i], ester[i]) < 1e-6
    own = chematic.reaction_coords(MAPPED, align_products=False)["products"][0]
    assert own != ester
