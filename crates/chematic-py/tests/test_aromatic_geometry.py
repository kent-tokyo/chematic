import numpy as np
import pytest
import chematic


def test_rings_and_parallel_stacking():
    angles = np.arange(6) * (2 * np.pi / 6)
    a = np.column_stack((np.cos(angles), np.sin(angles), np.zeros(6)))
    b = a + [0.5, 0., 3.4]
    mol = chematic.from_smiles('c1ccccc1')
    rings = chematic.aromatic_ring_geometries(mol, a, 1e-8)
    assert len(rings) == 1 and len(rings[0]['atoms']) == 6
    np.testing.assert_allclose(rings[0]['centroid'], [0,0,0], atol=1e-14)
    result = chematic.ring_stacking_geometry(np.vstack((a,b)), list(range(6)), list(range(6,12)), 1e-8, 4., 15., 1.)
    assert result['parallel_candidate']
    assert result['centroid_distance'] == pytest.approx(np.hypot(.5,3.4))
    assert result['lateral_offset_a'] == pytest.approx(.5)
    assert result['max_lateral_offset'] == 1.
    with pytest.raises(ValueError):
        chematic.ring_stacking_geometry(np.vstack((a,b)), list(range(6)), list(range(6)), 1e-8, 4., 15., 1.)
