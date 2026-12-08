//! Refusals of wrapping and minimum-image searches on hostile input.
use chematic_trajectory::periodic::{PeriodicError, minimum_image, wrap};

const CUBE: [[f64; 3]; 3] = [[10., 0., 0.], [0., 10., 0.], [0., 0., 10.]];

#[test]
fn wrap_refuses_nonfinite_and_far_positions() {
    assert_eq!(
        wrap(CUBE, [0.; 3], [f64::NAN, 0., 0.]),
        Err(PeriodicError::NonFiniteCoordinate)
    );
    assert_eq!(
        wrap(CUBE, [0.; 3], [1e12, 0., 0.]),
        Err(PeriodicError::SearchLimit)
    );
    assert_eq!(
        wrap([[0.; 3]; 3], [0.; 3], [1., 0., 0.]),
        Err(PeriodicError::InvalidCell)
    );
}

#[test]
fn minimum_image_refuses_overflowing_and_far_displacements() {
    assert_eq!(
        minimum_image(CUBE, [-f64::MAX, 0., 0.], [f64::MAX, 0., 0.]),
        Err(PeriodicError::NonFiniteCoordinate)
    );
    assert_eq!(
        minimum_image(CUBE, [0.; 3], [1e12, 0., 0.]),
        Err(PeriodicError::SearchLimit)
    );
}
