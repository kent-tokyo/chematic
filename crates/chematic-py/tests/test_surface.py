import pytest
import chematic


def test_cube_to_surface_and_interpolation():
    grid = chematic.VolumetricGrid((0., 0., 0.), [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]],
                                  (2, 2, 2), [0., 0., 0., 0., 1., 1., 1., 1.], units="bohr")
    cube = grid.to_cube()
    parsed = chematic.VolumetricGrid.from_cube(cube)
    assert parsed.interpolate((0.25, 0.4, 0.7)) == pytest.approx(0.25)
    mesh = parsed.isosurface(0.5)
    assert mesh["units"] == "bohr"
    assert len(mesh["vertices"]) == 4 and len(mesh["triangles"]) == 2
    assert all(v[0] == pytest.approx(0.5) for v in mesh["vertices"])
    with pytest.raises(ValueError, match="TriangleLimit"):
        parsed.isosurface(0.5, max_triangles=0)
    with pytest.raises(ValueError, match="AmbiguousCell"):
        parsed.isosurface(0.)
    assert isinstance(parsed.isosurface(0., method="tetrahedral")["triangles"], list)


def test_tetrahedral_surface_through_grid_nodes():
    grid = chematic.VolumetricGrid((0., 0., 0.), [[1.,0.,0.],[0.,1.,0.],[0.,0.,1.]],
                                  (3,2,2), [-1.] * 4 + [0.] * 4 + [1.] * 4)
    mesh = grid.isosurface(0., method="tetrahedral")
    assert len(mesh["triangles"]) > 0
    assert all(v[0] == pytest.approx(1.) for v in mesh["vertices"])
