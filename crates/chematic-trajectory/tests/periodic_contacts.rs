use chematic_trajectory::periodic_contacts::{
    ContactOptions, PeriodicContactsError, contacts_within,
};

fn opts(
    cutoff: f64,
    include_self: bool,
    max_pair_checks: usize,
    max_contacts: usize,
) -> ContactOptions {
    ContactOptions {
        cutoff,
        include_self,
        max_pair_checks,
        max_contacts,
    }
}

#[test]
fn skew_cell_contacts_match_independent_image_enumeration() {
    let cell = [[4., 0., 0.], [3.2, 2., 0.], [0.4, 0.3, 4.]];
    let points = [
        [0.1, 0.2, 0.3],
        [3.9, 0.1, 0.4],
        [2.8, 1.8, 0.3],
        [2., 1., 2.],
    ];
    let references = [2, 0];
    let targets = [3, 1, 2];
    let cutoff = 2.1;
    let contacts = contacts_within(
        cell,
        &points,
        &references,
        &targets,
        opts(cutoff, false, 6, 6),
    )
    .unwrap();
    let mut expected = Vec::new();
    for &i in &references {
        for &j in &targets {
            if i == j {
                continue;
            }
            let mut best = f64::INFINITY;
            for x in -5..=5 {
                for y in -5..=5 {
                    for z in -5..=5 {
                        let shift = [x as f64, y as f64, z as f64];
                        let d: [f64; 3] = std::array::from_fn(|axis| {
                            points[j][axis] - points[i][axis]
                                + (0..3).map(|k| shift[k] * cell[k][axis]).sum::<f64>()
                        });
                        best = best.min(d[0].hypot(d[1]).hypot(d[2]));
                    }
                }
            }
            if best <= cutoff {
                expected.push((i, j, best));
            }
        }
    }
    expected.sort_by_key(|x| (x.0, x.1));
    assert_eq!(contacts.len(), expected.len());
    for (actual, &(i, j, distance)) in contacts.iter().zip(&expected) {
        assert_eq!((actual.source, actual.target), (i, j));
        assert!((actual.distance - distance).abs() < 1e-10);
    }
}
#[test]
fn validates_limits_self_pairs_and_invalid_inputs() {
    let cell = [[10., 0., 0.], [0., 10., 0.], [0., 0., 10.]];
    let points = [[9., 0., 0.], [1., 0., 0.]];
    let c = contacts_within(cell, &points, &[1, 0], &[0], opts(2.1, true, 2, 2)).unwrap();
    assert_eq!(
        c.iter().map(|x| (x.source, x.target)).collect::<Vec<_>>(),
        [(0, 0), (1, 0)]
    );
    assert!((c[1].distance - 2.).abs() < 1e-10);
    assert!(matches!(
        contacts_within(cell, &points, &[0, 0], &[1], opts(3., false, 2, 2)),
        Err(PeriodicContactsError::InvalidSelection)
    ));
    assert!(matches!(
        contacts_within(cell, &points, &[0], &[1], opts(3., false, 0, 2)),
        Err(PeriodicContactsError::Limit)
    ));
    assert!(matches!(
        contacts_within(cell, &points, &[0], &[1], opts(3., false, 1, 0)),
        Err(PeriodicContactsError::Limit)
    ));
    assert!(matches!(
        contacts_within(cell, &points, &[0], &[1], opts(f64::NAN, false, 1, 1)),
        Err(PeriodicContactsError::InvalidCutoff)
    ));
    assert!(matches!(
        contacts_within([[0.; 3]; 3], &points, &[], &[], opts(1., false, 0, 0)),
        Err(PeriodicContactsError::Periodic(_))
    ));
}

#[test]
fn nearest_is_ordered_and_uses_periodic_distance() {
    use chematic_trajectory::periodic_contacts::nearest_neighbors;
    let cell = [[10., 0., 0.], [0., 10., 0.], [0., 0., 10.]];
    let points = [[9., 0., 0.], [1., 0., 0.], [4., 0., 0.], [7., 0., 0.]];
    let result = nearest_neighbors(cell, &points, &[0, 2], &[3, 1], false, 4).unwrap();
    assert_eq!(result[0].as_ref().unwrap().target, 1);
    assert!((result[0].as_ref().unwrap().distance - 2.).abs() < 1e-10);
    assert_eq!(result[1].as_ref().unwrap().target, 1);
    let missing = nearest_neighbors(cell, &points, &[0], &[0], false, 1).unwrap();
    assert!(missing[0].is_none());
    assert!(matches!(
        nearest_neighbors(cell, &points, &[0, 2], &[1, 3], false, 3),
        Err(PeriodicContactsError::Limit)
    ));
}

#[test]
fn invalid_cells_and_coordinates_are_refused() {
    use chematic_trajectory::periodic_contacts::nearest_neighbors;
    let cell = [[10., 0., 0.], [0., 10., 0.], [0., 0., 10.]];
    let bad = [[f64::NAN, 0., 0.], [1., 0., 0.]];
    assert!(matches!(
        nearest_neighbors(cell, &bad, &[0], &[1], false, 4),
        Err(PeriodicContactsError::InvalidCoordinate)
    ));
    assert!(matches!(
        nearest_neighbors([[0.; 3]; 3], &[[0.; 3]], &[0], &[0], true, 4),
        Err(PeriodicContactsError::Periodic(_))
    ));
    let far = [[0.; 3], [1e12, 0., 0.]];
    assert!(matches!(
        nearest_neighbors(cell, &far, &[0], &[1], false, 4),
        Err(PeriodicContactsError::Periodic(_))
    ));
}
