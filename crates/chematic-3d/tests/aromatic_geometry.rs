use chematic_3d::aromatic_geometry::{
    RingGeometryError, StackingCriteria, aromatic_rings, ring_geometry, stacking_geometry,
};

fn hex(z: f64, x: f64) -> Vec<[f64; 3]> {
    (0..6)
        .map(|i| {
            let theta = std::f64::consts::TAU * i as f64 / 6.;
            [theta.cos() + x, theta.sin(), z]
        })
        .collect()
}
fn criteria() -> StackingCriteria {
    StackingCriteria {
        max_centroid_distance: 4.,
        max_normal_angle_degrees: 15.,
        max_lateral_offset: 1.,
    }
}
#[test]
fn aromatic_ring_plane_and_parallel_offset() {
    let molecule = chematic_smiles::parse("c1ccccc1").unwrap();
    let a = hex(0., 0.);
    let b = hex(3.4, 0.5);
    let rings = aromatic_rings(&molecule, &a, 1e-8, 100, 10, 10).unwrap();
    assert_eq!(rings.len(), 1);
    assert_eq!(rings[0].atoms.len(), 6);
    assert!(rings[0].centroid.iter().all(|v| v.abs() < 1e-14));
    assert!((rings[0].normal[2].abs() - 1.).abs() < 1e-14);
    let other = ring_geometry(&b, &[5, 4, 3, 2, 1, 0], 1e-8, 10).unwrap();
    let result = stacking_geometry(&rings[0], &other, criteria()).unwrap();
    assert!(result.parallel_candidate);
    assert!((result.centroid_distance - (3.4f64.hypot(0.5))).abs() < 1e-12);
    assert!(result.normal_angle_degrees < 1e-5);
    assert!((result.lateral_offset_a - 0.5).abs() < 1e-12);
    assert!(
        !stacking_geometry(
            &rings[0],
            &other,
            StackingCriteria {
                max_lateral_offset: 0.4,
                ..criteria()
            }
        )
        .unwrap()
        .parallel_candidate
    );
}
#[test]
fn rejects_degenerate_nonplanar_and_limits() {
    let line = [[0., 0., 0.], [1., 0., 0.], [2., 0., 0.]];
    assert!(matches!(
        ring_geometry(&line, &[0, 1, 2], 0.1, 5),
        Err(RingGeometryError::Degenerate)
    ));
    let mut points = hex(0., 0.);
    points[0][2] = 0.5;
    assert!(matches!(
        ring_geometry(&points, &[0, 1, 2, 3, 4, 5], 0.01, 10),
        Err(RingGeometryError::NonPlanar)
    ));
    assert!(matches!(
        ring_geometry(&points, &[0, 1, 2, 3, 4, 5], 1., 5),
        Err(RingGeometryError::Limit)
    ));
    assert!(matches!(
        ring_geometry(&points, &[0, 0, 1], 1., 5),
        Err(RingGeometryError::InvalidInput)
    ));
}
