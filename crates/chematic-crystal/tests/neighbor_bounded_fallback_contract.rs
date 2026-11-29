use chematic_core::Element;
use chematic_crystal::{FractionalCoord, Lattice, PeriodicSite, PeriodicStructure, SiteSpecies};

fn structure(matrix: [[f64; 3]; 3]) -> PeriodicStructure {
    let site = |frac: [f64; 3], element| {
        PeriodicSite::new(
            vec![SiteSpecies::full(element)],
            FractionalCoord::new(frac),
            None,
        )
        .unwrap()
    };
    PeriodicStructure::new(
        Lattice::from_matrix(matrix).unwrap(),
        vec![
            site([0.0, 0.0, 0.0], Element::NA),
            site([0.5, 0.5, 0.5], Element::CL),
        ],
    )
    .unwrap()
}

#[test]
fn permuted_axes_fall_back_to_the_bounded_image_search() {
    // A zero diagonal entry disables the axis-aligned cell list.
    let permuted = structure([[0.0, 4.0, 0.0], [4.0, 0.0, 0.0], [0.0, 0.0, 4.0]]);
    let cubic = structure([[4.0, 0.0, 0.0], [0.0, 4.0, 0.0], [0.0, 0.0, 4.0]]);
    let a = permuted.neighbors_within(3.6).unwrap();
    let b = cubic.neighbors_within(3.6).unwrap();
    assert_eq!(a.len(), b.len());
}
