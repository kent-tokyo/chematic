//! Configuration and per-frame refusals of the distribution and RDF accumulators.
use chematic_trajectory::Frame;
use chematic_trajectory::distribution::{Distribution, DistributionError, Observables};
use chematic_trajectory::rdf::{RdfAccumulator, RdfError};

fn frame(positions: Vec<[f64; 3]>, cell: Option<[[f64; 3]; 3]>) -> Frame {
    Frame {
        positions,
        velocities: None,
        forces: None,
        cell,
        time_ps: None,
        step: None,
    }
}

const CUBE: [[f64; 3]; 3] = [[10., 0., 0.], [0., 10., 0.], [0., 0., 10.]];

#[test]
fn distribution_refusals() {
    let pairs = || Observables::Distances(vec![[0, 1]]);
    assert!(matches!(
        Distribution::new(2, pairs(), false, 1., 1., 4, 10),
        Err(DistributionError::InvalidConfiguration)
    ));
    let mut d = Distribution::new(2, pairs(), false, 0., 5., 4, 10).unwrap();
    assert!(matches!(
        d.push(&frame(vec![[0.; 3]], None)),
        Err(DistributionError::AtomCountMismatch)
    ));
    assert!(matches!(
        d.push(&frame(vec![[-f64::MAX, 0., 0.], [f64::MAX, 0., 0.]], None)),
        Err(DistributionError::NumericOverflow)
    ));
    assert!(matches!(
        d.push(&frame(
            vec![
                [-f64::MAX / 2., -f64::MAX / 2., 0.],
                [f64::MAX / 2., f64::MAX / 2., 0.]
            ],
            None
        )),
        Err(DistributionError::NumericOverflow)
    ));
    let mut p = Distribution::new(2, pairs(), true, 0., 5., 4, 10).unwrap();
    assert!(matches!(
        p.push(&frame(vec![[0.; 3], [1e12, 0., 0.]], Some(CUBE))),
        Err(DistributionError::Periodic(_))
    ));
    let angles = Observables::Angles(vec![[0, 1, 2]]);
    let mut a = Distribution::new(3, angles, false, 0., 4., 4, 10).unwrap();
    let huge = f64::MAX / 2.;
    let _ = a.push(&frame(
        vec![[huge, huge, 0.], [-huge, -huge, 0.], [huge, -huge, 0.]],
        None,
    ));
    assert_eq!(d.frames(), 0);
}

#[test]
fn rdf_refusals() {
    assert!(matches!(
        RdfAccumulator::new(2, &[0], &[1], 0., 4, 10),
        Err(RdfError::InvalidConfiguration)
    ));
    assert!(matches!(
        RdfAccumulator::new(2, &[0, 0], &[1], 1., 4, 10),
        Err(RdfError::InvalidSelection)
    ));
    let mut r = RdfAccumulator::new(2, &[0], &[1], 1., 4, 10).unwrap();
    assert!(matches!(
        r.push(&frame(vec![[0.; 3]], Some(CUBE))),
        Err(RdfError::AtomCountMismatch)
    ));
    assert!(matches!(
        r.push(&frame(vec![[0.; 3], [f64::NAN, 0., 0.]], Some(CUBE))),
        Err(RdfError::NonFiniteCoordinate)
    ));
    assert!(matches!(
        r.push(&frame(vec![[0.; 3], [1., 0., 0.]], Some([[0.; 3]; 3]))),
        Err(RdfError::InvalidCell)
    ));
    assert!(matches!(
        r.push(&frame(vec![[0.; 3], [1e12, 0., 0.]], Some(CUBE))),
        Err(RdfError::PeriodicSearch)
    ));
}

#[test]
fn rdf_self_only_selection_has_no_pairs() {
    assert!(matches!(
        RdfAccumulator::new(2, &[0], &[0], 1., 4, 10),
        Err(RdfError::InvalidSelection)
    ));
}
