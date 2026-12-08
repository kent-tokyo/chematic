use chematic_3d::{
    radius_graph::RadiusGraphLimits,
    spatial_selection::{SpatialError, contacts_within, nearest_neighbors},
};
fn limits() -> RadiusGraphLimits {
    RadiusGraphLimits {
        max_points: 100,
        max_candidate_pairs: 10000,
        max_edges: 10000,
    }
}
#[test]
fn contacts_match_exhaustive_directed_selection() {
    let points = [
        [0., 0., 0.],
        [1., 0., 0.],
        [-1., 0., 0.],
        [0., 2., 0.],
        [0., 0., 0.],
    ];
    let refs = [4, 0, 3];
    let targets = [3, 2, 1, 0];
    let contacts = contacts_within(&points, &refs, &targets, 1., true, limits()).unwrap();
    let mut expected = Vec::new();
    for &i in &refs {
        for &j in &targets {
            let d: [f64; 3] = std::array::from_fn(|k| points[j][k] - points[i][k]);
            let r = d[0].hypot(d[1]).hypot(d[2]);
            if r <= 1. {
                expected.push((i, j, r));
            }
        }
    }
    expected.sort_by_key(|&(i, j, _)| (i, j));
    assert_eq!(
        contacts
            .iter()
            .map(|e| (e.source, e.target, e.distance))
            .collect::<Vec<_>>(),
        expected
    );
    assert!(
        contacts_within(&points, &[], &targets, 1., false, limits())
            .unwrap()
            .is_empty()
    );
    assert!(matches!(
        contacts_within(&points, &[0, 0], &targets, 1., false, limits()),
        Err(SpatialError::InvalidSelection)
    ));
}
#[test]
fn nearest_is_deterministic_and_respects_limits() {
    let points = [[0., 0., 0.], [1., 0., 0.], [-1., 0., 0.]];
    let nearest = nearest_neighbors(&points, &[0, 2], &[2, 1], false, 10, 10).unwrap();
    assert_eq!(nearest[0].unwrap().target, 1);
    assert_eq!(nearest[1].unwrap().target, 1);
    assert!(nearest_neighbors(&points, &[0], &[0], false, 10, 1).unwrap()[0].is_none());
    assert!(matches!(
        nearest_neighbors(&points, &[0, 1], &[1, 2], false, 10, 3),
        Err(SpatialError::Limit)
    ));
}

#[test]
fn limits_coordinates_and_overflow_are_refused() {
    let points = [[0., 0., 0.], [1., 0., 0.], [f64::NAN, 0., 0.]];
    let small = RadiusGraphLimits {
        max_points: 1,
        ..limits()
    };
    assert!(matches!(
        contacts_within(&points, &[0], &[1], 2., false, small),
        Err(SpatialError::Limit)
    ));
    assert!(matches!(
        contacts_within(&points, &[], &[2], 2., false, limits()),
        Err(SpatialError::InvalidCoordinate)
    ));
    assert!(
        contacts_within(&points, &[], &[1], 2., false, limits())
            .unwrap()
            .is_empty()
    );
    let one_edge = RadiusGraphLimits {
        max_edges: 0,
        ..limits()
    };
    assert!(matches!(
        contacts_within(&points[..2], &[0], &[0], 2., true, one_edge),
        Err(SpatialError::Limit)
    ));
    assert!(matches!(
        nearest_neighbors(&points, &[0], &[1], false, 1, 10),
        Err(SpatialError::Limit)
    ));
    assert!(matches!(
        nearest_neighbors(&points, &[0], &[2], false, 10, 10),
        Err(SpatialError::InvalidCoordinate)
    ));
    let far = [[-f64::MAX, 0., 0.], [f64::MAX, 0., 0.]];
    assert!(matches!(
        nearest_neighbors(&far, &[0], &[1], false, 10, 10),
        Err(SpatialError::NumericOverflow)
    ));
    assert!(!SpatialError::Limit.to_string().is_empty());
    assert!(
        !chematic_3d::radius_graph::RadiusGraphError::EdgeLimit
            .to_string()
            .is_empty()
    );
}
