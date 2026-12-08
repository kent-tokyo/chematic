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


def test_interpolate_many_maps_other_field_on_mesh_vertices():
    shape = (2, 2, 2)
    axes = [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]]
    source = chematic.VolumetricGrid((0., 0., 0.), axes, shape, [0., 0., 0., 0., 1., 1., 1., 1.])
    other = chematic.VolumetricGrid((0., 0., 0.), axes, shape, [3., 3., 3., 3., 5., 5., 5., 5.])
    vertices = source.isosurface(0.5)["vertices"]
    assert other.interpolate_many(vertices) == pytest.approx([4.] * len(vertices))
    with pytest.raises(ValueError):
        other.interpolate_many(vertices, max_points=1)
    with pytest.raises(ValueError):
        other.interpolate_many([(0., 0., 0.), (2., 0., 0.)])


def test_mesh_metrics_open_closed_and_invalid():
    open_vertices = [(0., 0., 0.), (1., 0., 0.), (0., 1., 0.)]
    metrics = chematic.surface_mesh_metrics(open_vertices, [(0, 1, 2)])
    assert metrics["area"] == pytest.approx(0.5)
    assert metrics["vertex_normals"] == [[0., 0., 1.]] * 3
    assert metrics["signed_volume"] is None
    tetra = open_vertices + [(0., 0., 1.)]
    closed = chematic.surface_mesh_metrics(tetra, [(0, 2, 1), (0, 1, 3), (0, 3, 2), (1, 2, 3)])
    assert closed["signed_volume"] == pytest.approx(1. / 6.)
    with pytest.raises(ValueError):
        chematic.surface_mesh_metrics(open_vertices, [(0, 1, 3)])


def test_mesh_volume_is_stable_for_translated_disconnected_shells():
    faces = [(0, 2, 1), (0, 1, 3), (0, 3, 2), (1, 2, 3)]

    def tetra(offset):
        return [(offset, offset, offset), (offset + 1., offset, offset),
                (offset, offset + 1., offset), (offset, offset, offset + 1.)]

    vertices = tetra(0.) + tetra(1e9)
    triangles = faces + [tuple(i + 4 for i in face) for face in faces]
    metrics = chematic.surface_mesh_metrics(vertices, triangles)
    assert metrics["signed_volume"] == pytest.approx(1. / 3., abs=1e-12)
