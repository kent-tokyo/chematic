use chematic_trajectory::{
    Frame,
    distribution::{Distribution, DistributionError, Observables},
};
use std::f64::consts::PI;

fn frame(positions: Vec<[f64; 3]>) -> Frame {
    Frame {
        positions,
        velocities: None,
        forces: None,
        cell: None,
        time_ps: None,
        step: None,
    }
}

#[test]
fn distance_bins_stream_and_count_the_upper_edge_as_outside() {
    let mut hist = Distribution::new(
        3,
        Observables::Distances(vec![[0, 1], [1, 2], [0, 2]]),
        false,
        0.0,
        3.0,
        3,
        3,
    )
    .unwrap();
    let f = frame(vec![[0., 0., 0.], [1., 0., 0.], [3., 0., 0.]]);
    hist.push(&f).unwrap();
    hist.push(&f).unwrap();
    assert_eq!(hist.counts(), &[0, 2, 2]);
    assert_eq!(hist.outside(), 2);
    assert_eq!(hist.frames(), 2);
}

#[test]
fn angles_and_failed_frame_are_atomic() {
    let mut hist = Distribution::new(
        4,
        Observables::Angles(vec![[0, 1, 2], [0, 1, 3]]),
        false,
        0.0,
        PI + 0.01,
        2,
        2,
    )
    .unwrap();
    let mut f = frame(vec![
        [1., 0., 0.],
        [0., 0., 0.],
        [0., 1., 0.],
        [-1., 0., 0.],
    ]);
    hist.push(&f).unwrap();
    assert_eq!(hist.counts(), &[1, 1]);
    f.positions[3] = f.positions[1];
    assert!(matches!(
        hist.push(&f),
        Err(DistributionError::DegenerateAngle)
    ));
    assert_eq!(hist.counts(), &[1, 1]);
    assert_eq!(hist.frames(), 1);
    f.positions[3][0] = f64::NAN;
    assert!(matches!(
        hist.push(&f),
        Err(DistributionError::NonFiniteCoordinate)
    ));
    assert_eq!(hist.counts(), &[1, 1]);
}

#[test]
fn periodic_minimum_image_and_invalid_selections() {
    let mut hist =
        Distribution::new(2, Observables::Distances(vec![[0, 1]]), true, 0., 4., 4, 1).unwrap();
    let mut f = frame(vec![[9.5, 0., 0.], [2., 0., 0.]]);
    assert!(matches!(hist.push(&f), Err(DistributionError::MissingCell)));
    f.cell = Some([[10., 0., 0.], [0., 10., 0.], [0., 0., 10.]]);
    hist.push(&f).unwrap();
    assert_eq!(hist.counts(), &[0, 0, 1, 0]);
    assert!(
        Distribution::new(2, Observables::Distances(vec![[0, 0]]), false, 0., 1., 1, 1).is_err()
    );
    assert!(
        Distribution::new(2, Observables::Distances(vec![[0, 1]]), false, 0., 1., 1, 0).is_err()
    );
}
