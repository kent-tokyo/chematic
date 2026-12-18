import pytest
import chematic


def test_point_charge_grid_and_cube_export():
    axes = [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]]
    grid = chematic.point_charge_potential_grid([[0., 0., 0.]], [1.], [1., 0., 0.], axes, [2, 1, 1], epsilon_r=2.)
    assert grid.get(0, 0, 0) == pytest.approx(7.1998227392)
    assert grid.get(1, 0, 0) == pytest.approx(3.5999113696)
    assert grid.to_cube()
    with pytest.raises(ValueError, match='same length'):
        chematic.point_charge_potential_grid([[0., 0., 0.]], [], [1., 0., 0.], axes, [1, 1, 1])
    with pytest.raises(ValueError, match='CoincidentPoint'):
        chematic.point_charge_potential_grid([[0., 0., 0.]], [1.], [0., 0., 0.], axes, [1, 1, 1])
