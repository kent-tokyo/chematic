use chematic_mol::{GridUnits, VolumetricGrid};
use chematic_surface::{GridSampler, SurfaceError};

fn grid() -> VolumetricGrid {
    let mut values = Vec::new();
    for i in 0..3 {
        for j in 0..3 {
            for k in 0..3 {
                values.push(2. * i as f64 - 3. * j as f64 + 4. * k as f64);
            }
        }
    }
    VolumetricGrid {
        origin: [3., -2., 1.],
        axes: [[2., 0., 0.], [0.5, 1., 0.], [0.2, 0.3, 1.]],
        shape: [3, 3, 3],
        values,
        atoms: vec![],
        units: GridUnits::Angstrom,
    }
}

#[test]
fn skewed_grid_recovers_linear_field() {
    let grid = grid();
    let sampler = GridSampler::new(&grid).unwrap();
    for (a, b, c) in [(0.2, 1.4, 0.7), (1.5, 0.5, 1.25), (0., 0., 0.)] {
        let point = [3. + 2. * a + 0.5 * b + 0.2 * c, -2. + b + 0.3 * c, 1. + c];
        assert!((sampler.sample(point).unwrap() - (2. * a - 3. * b + 4. * c)).abs() < 1e-10);
    }
    assert!(matches!(
        sampler.sample([100., 0., 0.]),
        Err(SurfaceError::OutsideGrid)
    ));
    assert!(matches!(
        sampler.sample([f64::NAN, 0., 0.]),
        Err(SurfaceError::NonFinitePoint)
    ));
}

#[test]
fn rejects_invalid_and_singular_grids() {
    let mut singular = grid();
    singular.axes[2] = singular.axes[1];
    assert!(matches!(
        GridSampler::new(&singular),
        Err(SurfaceError::DegenerateAxes)
    ));
    let mut grid = grid();
    grid.values.pop();
    assert!(matches!(
        GridSampler::new(&grid),
        Err(SurfaceError::Grid(_))
    ));
}

#[test]
fn slice_preserves_axis_order_and_skewed_coordinates() {
    let grid = grid();
    let slice = chematic_surface::grid_slice(&grid, 1, 1).unwrap();
    assert_eq!(slice.shape, [3, 3]);
    assert_eq!(slice.values.len(), 9);
    assert_eq!(slice.values[5], 2.0 - 3.0 + 8.0);
    let expected = [5.9, -0.4, 3.];
    for (a, b) in slice.positions[5].iter().zip(expected) {
        assert!((a - b).abs() < 1e-12);
    }
    assert!(matches!(
        chematic_surface::grid_slice(&grid, 3, 0),
        Err(SurfaceError::InvalidSlice)
    ));
}

#[test]
fn sample_mesh_vertices_from_another_field() {
    let source = grid();
    let sampler = GridSampler::new(&source).unwrap();
    let mesh = chematic_surface::mesh::isosurface(&source, 0.5, 1000).unwrap();
    let mut other = source.clone();
    for value in &mut other.values {
        *value = 2.0 * *value + 7.0;
    }
    let mapped = GridSampler::new(&other)
        .unwrap()
        .sample_points(&mesh.vertices, 1000)
        .unwrap();
    assert!(!mapped.is_empty());
    for (point, value) in mesh.vertices.iter().zip(mapped) {
        assert!((value - (2.0 * sampler.sample(*point).unwrap() + 7.0)).abs() < 1e-10);
    }
    assert!(matches!(
        sampler.sample_points(&mesh.vertices, 0),
        Err(SurfaceError::PointLimit)
    ));
    assert!(matches!(
        sampler.sample_points(&[[3., -2., 1.], [100., 0., 0.]], 2),
        Err(SurfaceError::OutsideGrid)
    ));
}

fn unit_grid(axes: [[f64; 3]; 3], values: Vec<f64>) -> VolumetricGrid {
    VolumetricGrid {
        origin: [0.; 3],
        axes,
        shape: [2, 2, 2],
        values,
        atoms: vec![],
        units: GridUnits::Angstrom,
    }
}

#[test]
fn sampler_refuses_overflow_and_nearly_coplanar_axes() {
    let cube = [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]];
    let flat = unit_grid([[1., 0., 0.], [0., 1., 0.], [1., 1., 1e-14]], vec![0.; 8]);
    assert!(matches!(
        GridSampler::new(&flat),
        Err(SurfaceError::DegenerateAxes)
    ));
    let mut zero = unit_grid(cube, vec![0.; 8]);
    zero.origin = [-f64::MAX, 0., 0.];
    let sampler = GridSampler::new(&zero).unwrap();
    assert!(matches!(
        sampler.sample([f64::MAX, 0., 0.]),
        Err(SurfaceError::NumericOverflow)
    ));
    let tiny = unit_grid(
        [[1e-300, 0., 0.], [0., 1e-300, 0.], [0., 0., 1e-300]],
        vec![0.; 8],
    );
    if let Ok(s) = GridSampler::new(&tiny) {
        assert!(s.sample([1e10, 0., 0.]).is_err());
    }
}
