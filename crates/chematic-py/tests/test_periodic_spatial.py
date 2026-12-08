import pytest
import chematic


def test_smarts_sets_can_be_combined_with_periodic_contacts():
    mol = chematic.from_smiles("COC")
    oxygens = sorted({i for match in chematic.smarts_find("[O]", mol) for i in match})
    carbons = sorted({i for match in chematic.smarts_find("[C]", mol) for i in match})
    points = [(9., 0., 0.), (0., 0., 0.), (2., 0., 0.)]
    cell = [[10., 0., 0.], [0., 10., 0.], [0., 0., 10.]]
    contacts = chematic.periodic_spatial_contacts(points, oxygens, carbons, cell, 1.5)
    assert len(contacts) == 1
    assert contacts[0][:2] == (1, 0)
    assert contacts[0][2] == pytest.approx(1.)
    nearest = chematic.periodic_spatial_nearest(points, oxygens, carbons, cell)
    assert nearest[0][:2] == (1, 0)
    assert nearest[0][2] == pytest.approx(1.)
    with pytest.raises(ValueError):
        chematic.periodic_spatial_contacts(points, oxygens, carbons, cell, 2., max_pair_checks=1)
    with pytest.raises(ValueError):
        chematic.periodic_spatial_nearest(points, [0, 0], carbons, cell)
