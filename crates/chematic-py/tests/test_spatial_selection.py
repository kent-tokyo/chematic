import numpy as np
import pytest
import chematic


def test_smarts_indices_with_spatial_selection():
    mol = chematic.from_smiles('COC')
    coords = np.array([[0.,0.,0.],[1.,0.,0.],[3.,0.,0.]])
    oxygen = sorted({i for match in chematic.smarts_find('[O]', mol) for i in match})
    carbon = sorted({i for match in chematic.smarts_find('[C]', mol) for i in match})
    assert oxygen == [1] and carbon == [0,2]
    assert chematic.select_within(coords, oxygen, carbon, 1.1) == [0]
    assert chematic.spatial_contacts(coords, oxygen, carbon, 2.) == [(1,0,1.),(1,2,2.)]
    assert chematic.nearest_atoms(coords, [1], [2,0]) == [(0,1.)]
    assert chematic.nearest_atoms(coords, [1], [1]) == [None]
    with pytest.raises(ValueError):
        chematic.select_within(coords, [1,1], carbon, 1.)
    with pytest.raises(ValueError):
        chematic.nearest_atoms(coords, [0,1], [1,2], max_pair_checks=3)
