use chematic_mol::{GridUnits, VolumetricGrid};
use chematic_surface::{SurfaceError, mesh::isosurface};
use std::collections::HashMap;

#[test]
fn sphere_mesh_is_closed_and_approaches_known_area() {
    let n = 25;
    let h = 0.1;
    let mut values = Vec::new();
    for i in 0..n {
        for j in 0..n {
            for k in 0..n {
                let x = i as f64 * h - 1.2;
                let y = j as f64 * h - 1.2;
                let z = k as f64 * h - 1.2;
                values.push(x * x + y * y + z * z);
            }
        }
    }
    let grid = VolumetricGrid {
        origin: [-1.2; 3],
        axes: [[h, 0., 0.], [0., h, 0.], [0., 0., h]],
        shape: [n, n, n],
        values,
        atoms: vec![],
        units: GridUnits::Angstrom,
    };
    let level = 0.91357;
    let mesh = isosurface(&grid, level, 100_000).unwrap();
    let mut edges = HashMap::new();
    let mut area = 0.;
    for &[a, b, c] in &mesh.triangles {
        for (u, v) in [(a, b), (b, c), (c, a)] {
            *edges.entry((u.min(v), u.max(v))).or_insert(0usize) += 1;
        }
        let p = mesh.vertices[a];
        let q = mesh.vertices[b];
        let r = mesh.vertices[c];
        let u = [q[0] - p[0], q[1] - p[1], q[2] - p[2]];
        let v = [r[0] - p[0], r[1] - p[1], r[2] - p[2]];
        let cross = [
            u[1] * v[2] - u[2] * v[1],
            u[2] * v[0] - u[0] * v[2],
            u[0] * v[1] - u[1] * v[0],
        ];
        area += 0.5 * cross.iter().map(|x| x * x).sum::<f64>().sqrt();
    }
    assert!(!mesh.triangles.is_empty());
    assert!(edges.values().all(|&count| count == 2));
    assert!(
        (area - 4. * std::f64::consts::PI * level).abs() / (4. * std::f64::consts::PI * level)
            < 0.02
    );
    assert!(matches!(
        isosurface(&grid, level, 0),
        Err(SurfaceError::TriangleLimit)
    ));
    assert!((mesh.area().unwrap() - area).abs() < 1e-9);
    let expected_volume = 4. / 3. * std::f64::consts::PI * level.powf(1.5);
    assert!(
        (mesh.closed_signed_volume().unwrap().abs() - expected_volume).abs() / expected_volume
            < 0.03
    );
    assert_eq!(mesh.vertex_normals().unwrap().len(), mesh.vertices.len());
    let mut open = mesh.clone();
    open.triangles.pop();
    assert!(matches!(
        open.closed_signed_volume(),
        Err(SurfaceError::OpenOrInconsistentMesh)
    ));
}

#[test]
fn plane_uses_skewed_axes_and_ambiguous_faces_are_rejected() {
    let grid = VolumetricGrid {
        origin: [1., 2., 3.],
        axes: [[2., 0., 0.], [0.5, 1., 0.], [0.2, 0.3, 1.]],
        shape: [2, 2, 2],
        values: vec![0., 0., 0., 0., 1., 1., 1., 1.],
        atoms: vec![],
        units: GridUnits::Angstrom,
    };
    let mesh = isosurface(&grid, 0.5, 10).unwrap();
    assert_eq!(mesh.triangles.len(), 2);
    for v in &mesh.vertices {
        assert!(
            (v[0] - (2. + 0.5 * (v[1] - 2. - 0.3 * (v[2] - 3.)) + 0.2 * (v[2] - 3.))).abs() < 1e-12
        );
    }
    assert!(matches!(
        isosurface(&grid, 0., 10),
        Err(SurfaceError::AmbiguousCell)
    ));
    let mut ambiguous = grid;
    ambiguous.values = vec![0., 1., 1., 0., 0., 1., 1., 0.];
    assert!(matches!(
        isosurface(&ambiguous, 0.5, 10),
        Err(SurfaceError::AmbiguousCell)
    ));
    assert!(
        !chematic_surface::mesh::isosurface_tetrahedral(&ambiguous, 0.5, 100)
            .unwrap()
            .triangles
            .is_empty()
    );
}

#[test]
fn exported_mesh_has_correct_indices_and_rejects_invalid_geometry() {
    use chematic_surface::mesh::Mesh;
    let mesh = Mesh {
        vertices: vec![[0., 0., 0.], [1., 0., 0.], [0., 1., 0.]],
        triangles: vec![[0, 1, 2]],
    };
    let mut obj = Vec::new();
    mesh.write_obj(&mut obj).unwrap();
    assert_eq!(
        String::from_utf8(obj).unwrap(),
        "v 0 0 0\nv 1 0 0\nv 0 1 0\nf 1 2 3\n"
    );
    let mut ply = Vec::new();
    mesh.write_ply(&mut ply).unwrap();
    let text = String::from_utf8(ply).unwrap();
    assert!(
        text.contains("element vertex 3\n") && text.ends_with("0 0 0\n1 0 0\n0 1 0\n3 0 1 2\n")
    );
    let broken = Mesh {
        vertices: mesh.vertices,
        triangles: vec![[0, 1, 9]],
    };
    let mut out = Vec::new();
    assert!(broken.write_obj(&mut out).is_err());
    assert!(out.is_empty());
}

#[test]
fn tetrahedra_handle_equal_grid_nodes_and_closed_sphere() {
    use chematic_surface::mesh::isosurface_tetrahedral;
    let n = 9;
    let h = 0.5;
    let mut values = Vec::new();
    for i in 0..n {
        for j in 0..n {
            for k in 0..n {
                let x = i as f64 * h - 2.;
                let y = j as f64 * h - 2.;
                let z = k as f64 * h - 2.;
                values.push(x * x + y * y + z * z);
            }
        }
    }
    let grid = VolumetricGrid {
        origin: [-2.; 3],
        axes: [[h, 0., 0.], [0., h, 0.], [0., 0., h]],
        shape: [n, n, n],
        values,
        atoms: vec![],
        units: GridUnits::Angstrom,
    };
    let mesh = isosurface_tetrahedral(&grid, 1., 100_000).unwrap();
    assert!(!mesh.triangles.is_empty());
    assert!(mesh.closed_signed_volume().unwrap().abs() > 0.);
    assert_eq!(mesh.vertex_normals().unwrap().len(), mesh.vertices.len());
}

#[test]
fn refined_grids_converge_for_sphere_and_prolate_spheroid() {
    use chematic_surface::mesh::isosurface_tetrahedral;
    let pi = std::f64::consts::PI;
    let level: f64 = 0.93731;
    for (a, b) in [(1.0_f64, 1.0_f64), (1.0, 0.7)] {
        let major = a * level.sqrt();
        let minor = b * level.sqrt();
        let area_exact = if a == b {
            4.0 * pi * major * major
        } else {
            let e = (1.0 - (b / a).powi(2)).sqrt();
            2.0 * pi * minor * minor * (1.0 + major * e.asin() / (minor * e))
        };
        let volume_exact = 4.0 / 3.0 * pi * major * minor * minor;
        let mut previous = [(f64::INFINITY, f64::INFINITY); 2];
        for (n, h) in [(16, 0.2), (31, 0.1), (61, 0.05)] {
            let origin = [-1.53; 3];
            let mut values = Vec::with_capacity(n * n * n);
            for i in 0..n {
                for j in 0..n {
                    for k in 0..n {
                        let x = origin[0] + i as f64 * h;
                        let y = origin[1] + j as f64 * h;
                        let z = origin[2] + k as f64 * h;
                        values.push((x / a).powi(2) + (y / b).powi(2) + (z / b).powi(2));
                    }
                }
            }
            let grid = VolumetricGrid {
                origin,
                axes: [[h, 0., 0.], [0., h, 0.], [0., 0., h]],
                shape: [n, n, n],
                values,
                atoms: vec![],
                units: GridUnits::Angstrom,
            };
            for (method, mesh) in [
                isosurface(&grid, level, 200_000).unwrap(),
                isosurface_tetrahedral(&grid, level, 200_000).unwrap(),
            ]
            .into_iter()
            .enumerate()
            {
                let error = (
                    (mesh.area().unwrap() / area_exact - 1.).abs(),
                    (mesh.closed_signed_volume().unwrap().abs() / volume_exact - 1.).abs(),
                );
                assert!(
                    error.0 < previous[method].0 && error.1 < previous[method].1,
                    "method={method}, a={a}, b={b}, h={h}: {error:?}, previous {:?}",
                    previous[method]
                );
                previous[method] = error;
            }
        }
        for (method, error) in previous.into_iter().enumerate() {
            assert!(
                error.0 < 0.005 && error.1 < 0.005,
                "method={method}, a={a}, b={b}: {error:?}"
            );
        }
    }
}

#[test]
fn metrics_distinguish_open_and_closed_surfaces() {
    use chematic_surface::mesh::Mesh;
    let open = Mesh {
        vertices: vec![[0., 0., 0.], [1., 0., 0.], [0., 1., 0.]],
        triangles: vec![[0, 1, 2]],
    };
    let metrics = open.metrics().unwrap();
    assert!((metrics.area - 0.5).abs() < 1e-12);
    assert_eq!(metrics.vertex_normals, vec![[0., 0., 1.]; 3]);
    assert!(metrics.signed_volume.is_none());
    let closed = Mesh {
        vertices: vec![[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]],
        triangles: vec![[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]],
    };
    assert!((closed.metrics().unwrap().signed_volume.unwrap() - 1. / 6.).abs() < 1e-12);
    let invalid = Mesh {
        vertices: open.vertices,
        triangles: vec![[0, 1, 3]],
    };
    assert!(invalid.metrics().is_err());
}

#[test]
fn closed_volume_is_stable_under_translation_and_disconnected_shells() {
    use chematic_surface::mesh::Mesh;
    let tetra = |offset: f64| {
        vec![
            [offset, offset, offset],
            [offset + 1., offset, offset],
            [offset, offset + 1., offset],
            [offset, offset, offset + 1.],
        ]
    };
    let faces = vec![[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]];
    for offset in [0., 1e6, 1e9, 1e12] {
        let mesh = Mesh {
            vertices: tetra(offset),
            triangles: faces.clone(),
        };
        assert!(
            (mesh.closed_signed_volume().unwrap() - 1. / 6.).abs() < 1e-12,
            "offset {offset}"
        );
    }
    let mut vertices = tetra(0.);
    vertices.extend(tetra(1e9));
    let mut triangles = faces.clone();
    triangles.extend(faces.iter().map(|f| [f[0] + 4, f[1] + 4, f[2] + 4]));
    let mut mesh = Mesh {
        vertices,
        triangles,
    };
    assert!((mesh.closed_signed_volume().unwrap() - 1. / 3.).abs() < 1e-12);
    for face in &mut mesh.triangles[4..] {
        face.swap(1, 2);
    }
    assert!(mesh.closed_signed_volume().unwrap().abs() < 1e-12);
}

#[test]
fn mesh_metric_and_export_refusals() {
    use chematic_surface::mesh::{Mesh, MeshWriteError};
    let tri = vec![[0., 0., 0.], [1., 0., 0.], [0., 1., 0.]];
    let open = Mesh {
        vertices: tri.clone(),
        triangles: vec![[0, 1, 2]],
    };
    let metrics = open.metrics().unwrap();
    assert!(metrics.signed_volume.is_none());
    let empty = Mesh {
        vertices: tri.clone(),
        triangles: vec![],
    };
    assert!(matches!(
        empty.closed_signed_volume(),
        Err(SurfaceError::OpenOrInconsistentMesh)
    ));
    // An unused vertex has no normal.
    let unused = Mesh {
        vertices: vec![[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [5., 5., 5.]],
        triangles: vec![[0, 1, 2]],
    };
    assert!(matches!(
        unused.vertex_normals(),
        Err(SurfaceError::InvalidMesh)
    ));
    let degenerate = Mesh {
        vertices: vec![[0., 0., 0.], [1., 0., 0.], [2., 0., 0.]],
        triangles: vec![[0, 1, 2]],
    };
    assert!(matches!(degenerate.area(), Err(SurfaceError::InvalidMesh)));
    assert!(matches!(
        degenerate.vertex_normals(),
        Err(SurfaceError::InvalidMesh)
    ));
    assert!(matches!(
        degenerate.closed_signed_volume(),
        Err(SurfaceError::InvalidMesh)
    ));
    assert!(matches!(
        degenerate.metrics(),
        Err(SurfaceError::InvalidMesh)
    ));
    let repeated = Mesh {
        vertices: tri.clone(),
        triangles: vec![[0, 0, 1]],
    };
    assert!(repeated.area().is_err());
    let nonfinite = Mesh {
        vertices: vec![[0., 0., 0.], [1., 0., 0.], [0., f64::NAN, 0.]],
        triangles: vec![[0, 1, 2]],
    };
    assert!(nonfinite.area().is_err());
    let huge = Mesh {
        vertices: vec![
            [0., 0., 0.],
            [1e300, 0., 0.],
            [0., 1e300, 0.],
            [1e300, 1e300, 0.],
        ],
        triangles: vec![[0, 1, 2], [1, 3, 2]],
    };
    assert!(huge.area().is_err());
    let stray = Mesh {
        vertices: vec![[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [f64::NAN, 0., 0.]],
        triangles: vec![[0, 1, 2]],
    };
    assert!(matches!(
        stray.write_obj(Vec::new()),
        Err(MeshWriteError::Invalid(SurfaceError::InvalidMesh))
    ));
    assert!(matches!(
        stray.write_ply(Vec::new()),
        Err(MeshWriteError::Invalid(SurfaceError::InvalidMesh))
    ));
}

#[test]
fn isosurface_refuses_invalid_levels_and_triangle_budgets() {
    use chematic_surface::mesh::isosurface_tetrahedral;
    let n = 5;
    let values: Vec<f64> = (0..n * n * n)
        .map(|i| {
            let (x, y, z) = (
                (i / 25) as f64 - 2.,
                ((i / 5) % 5) as f64 - 2.,
                (i % 5) as f64 - 2.,
            );
            x * x + y * y + z * z
        })
        .collect();
    let grid = VolumetricGrid {
        origin: [0.; 3],
        axes: [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]],
        shape: [n, n, n],
        values,
        atoms: vec![],
        units: GridUnits::Angstrom,
    };
    assert!(matches!(
        isosurface(&grid, f64::NAN, 100),
        Err(SurfaceError::InvalidLevel)
    ));
    assert!(matches!(
        isosurface_tetrahedral(&grid, f64::INFINITY, 100),
        Err(SurfaceError::InvalidLevel)
    ));
    assert!(matches!(
        isosurface(&grid, 2.5, 1),
        Err(SurfaceError::TriangleLimit)
    ));
    assert!(matches!(
        isosurface_tetrahedral(&grid, 2.5, 1),
        Err(SurfaceError::TriangleLimit)
    ));
}

#[test]
fn exhaustive_three_level_cells_produce_valid_meshes() {
    use chematic_surface::mesh::{isosurface, isosurface_tetrahedral};
    let mut grid = VolumetricGrid {
        origin: [0.; 3],
        axes: [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]],
        shape: [2, 2, 2],
        values: vec![0.; 8],
        atoms: vec![],
        units: GridUnits::Angstrom,
    };
    for code in 0..3usize.pow(8) {
        let mut c = code;
        for value in grid.values.iter_mut() {
            *value = (c % 3) as f64 * 0.5;
            c /= 3;
        }
        let mesh = isosurface_tetrahedral(&grid, 0.5, 64).unwrap();
        assert!(
            mesh.triangles
                .iter()
                .flatten()
                .all(|&v| v < mesh.vertices.len())
        );
        if let Ok(mesh) = isosurface(&grid, 0.5, 64) {
            assert!(
                mesh.triangles
                    .iter()
                    .flatten()
                    .all(|&v| v < mesh.vertices.len())
            );
        }
    }
}

#[test]
fn triangle_area_and_normals_handle_extreme_finite_scales() {
    use chematic_surface::mesh::Mesh;
    for scale in [1e-100_f64, 1e100] {
        let mesh = Mesh {
            vertices: vec![[0.0, 0.0, 0.0], [scale, 0.0, 0.0], [0.0, scale, 0.0]],
            triangles: vec![[0, 1, 2]],
        };
        let expected = 0.5 * scale * scale;
        assert!((mesh.area().unwrap() / expected - 1.0).abs() < 1e-12);
        assert_eq!(mesh.vertex_normals().unwrap(), vec![[0.0, 0.0, 1.0]; 3]);
    }
}
