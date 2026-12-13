use chematic_core::{Atom, BondOrder, Element, MoleculeBuilder};
use chematic_trajectory::periodic_geometry::{
    PeriodicGeometryError, angle, reconstruct_molecules, torsion,
};

const CELL: [[f64; 3]; 3] = [[10., 0., 0.], [2., 9., 0.], [1., 1., 8.]];
#[test]
fn angles_and_torsions_match_mdanalysis_on_skew_cell() {
    // MDAnalysis 2.11.0 calc_angles/calc_dihedrals, using its triclinic_box.
    let a = [9.3, 0.1, 0.2];
    let b = [0.2, 0.3, 0.4];
    let c = [2.1, 8.7, 0.5];
    let d = [3.2, 8.9, 7.4];
    assert!((angle(CELL, a, b, c).unwrap() - 1.237971793748725).abs() < 1e-6);
    assert!((torsion(CELL, a, b, c, d).unwrap() - 1.4705276057475425).abs() < 1e-6);
    assert!(matches!(
        angle(CELL, b, b, c),
        Err(PeriodicGeometryError::Degenerate)
    ));
    assert!(matches!(
        torsion(CELL, b, b, c, d),
        Err(PeriodicGeometryError::Degenerate)
    ));
}

fn mol(cycle: bool) -> chematic_core::Molecule {
    let mut builder = MoleculeBuilder::new();
    let a = builder.add_atom(Atom::organic(Element::C));
    let b = builder.add_atom(Atom::organic(Element::C));
    let c = builder.add_atom(Atom::organic(Element::C));
    builder.add_atom(Atom::organic(Element::O));
    builder.add_bond(a, b, BondOrder::Single).unwrap();
    builder.add_bond(b, c, BondOrder::Single).unwrap();
    if cycle {
        builder.add_bond(c, a, BondOrder::Single).unwrap();
    }
    builder.build()
}
#[test]
fn reconstructs_bonds_without_moving_other_components() {
    let box10 = [[10., 0., 0.], [0., 10., 0.], [0., 0., 10.]];
    let wrapped = [[9., 0., 0.], [0., 0., 0.], [1., 0., 0.], [7., 1., 1.]];
    let unwrapped = reconstruct_molecules(box10, &wrapped, &mol(false), 1e-8, 10, 10).unwrap();
    for (actual, expected) in
        unwrapped
            .iter()
            .zip([[9., 0., 0.], [10., 0., 0.], [11., 0., 0.], [7., 1., 1.]])
    {
        for i in 0..3 {
            assert!((actual[i] - expected[i]).abs() < 1e-10);
        }
    }
    assert!(matches!(
        reconstruct_molecules(box10, &wrapped, &mol(false), 1e-8, 3, 10),
        Err(PeriodicGeometryError::Limit)
    ));
}
#[test]
fn refuses_periodic_cycle_that_cannot_close() {
    let box10 = [[10., 0., 0.], [0., 10., 0.], [0., 0., 10.]];
    let wrapped = [[0., 0., 0.], [4., 0., 0.], [8., 0., 0.], [0., 0., 0.]];
    assert!(matches!(
        reconstruct_molecules(box10, &wrapped, &mol(true), 1e-8, 10, 10),
        Err(PeriodicGeometryError::InconsistentCycle)
    ));
}

#[test]
fn reconstruction_refuses_bad_tolerance_shape_coordinates_and_query_bonds() {
    let mut builder = MoleculeBuilder::new();
    let a = builder.add_atom(Atom::organic(Element::C));
    let b = builder.add_atom(Atom::organic(Element::C));
    builder.add_bond(a, b, BondOrder::QueryAny).unwrap();
    let query = builder.build();
    let points = [[0.; 3], [1., 0., 0.]];
    assert!(matches!(
        reconstruct_molecules(CELL, &points, &query, -1., 10, 10),
        Err(PeriodicGeometryError::InvalidTolerance)
    ));
    assert!(matches!(
        reconstruct_molecules(CELL, &points[..1], &query, 0.1, 10, 10),
        Err(PeriodicGeometryError::AtomCountMismatch)
    ));
    assert!(matches!(
        reconstruct_molecules(CELL, &[[0.; 3], [f64::NAN, 0., 0.]], &query, 0.1, 10, 10),
        Err(PeriodicGeometryError::Periodic(_))
    ));
    assert!(matches!(
        reconstruct_molecules(CELL, &points, &query, 0.1, 10, 10),
        Err(PeriodicGeometryError::UnsupportedBond)
    ));
    assert!(matches!(
        angle(CELL, [f64::NAN, 0., 0.], [0.; 3], [1., 0., 0.]),
        Err(PeriodicGeometryError::Periodic(_))
    ));
}

#[test]
fn checked_reconstruction_rejects_half_cell_bonds_without_changing_legacy_api() {
    use chematic_trajectory::periodic_geometry::{
        CheckedReconstructionError, reconstruct_molecules_checked,
    };
    let box10 = [[10., 0., 0.], [0., 10., 0.], [0., 0., 10.]];
    let molecule = mol(false);
    for axis in 0..3 {
        for sign in [-1., 1.] {
            let mut tied = [[0.; 3]; 4];
            tied[1][axis] = sign * 5.;
            tied[2][axis] = sign * 4.;
            assert!(reconstruct_molecules(box10, &tied, &molecule, 1e-8, 10, 10).is_ok());
            assert!(matches!(
                reconstruct_molecules_checked(box10, &tied, &molecule, 1e-8, 10, 10),
                Err(CheckedReconstructionError::AmbiguousImage { .. })
            ));
        }
    }
}

#[test]
fn checked_reconstruction_accepts_unique_images_and_ignores_unbonded_ties() {
    use chematic_trajectory::periodic_geometry::reconstruct_molecules_checked;
    let box10 = [[10., 0., 0.], [0., 10., 0.], [0., 0., 10.]];
    let molecule = mol(false);
    let points = [[0., 0., 0.], [4.9999, 0., 0.], [4., 0., 0.], [5., 0., 0.]];
    let checked = reconstruct_molecules_checked(box10, &points, &molecule, 1e-8, 10, 10).unwrap();
    let legacy = reconstruct_molecules(box10, &points, &molecule, 1e-8, 10, 10).unwrap();
    assert_eq!(checked, legacy);
}

#[test]
fn checked_reconstruction_detects_skew_cell_ties() {
    use chematic_trajectory::periodic_geometry::{
        CheckedReconstructionError, reconstruct_molecules_checked,
    };
    let points = [[0., 0., 0.], [5., 0., 0.], [4., 0., 0.], [0., 0., 0.]];
    assert!(matches!(
        reconstruct_molecules_checked(CELL, &points, &mol(false), 1e-8, 10, 10),
        Err(CheckedReconstructionError::AmbiguousImage { .. })
    ));
}

#[test]
fn checked_reconstruction_preserves_existing_validation_errors() {
    use chematic_trajectory::periodic_geometry::{
        CheckedReconstructionError, reconstruct_molecules_checked,
    };
    let points = [[0.; 3]; 4];
    assert!(matches!(
        reconstruct_molecules_checked(CELL, &points, &mol(false), -1., 10, 10),
        Err(CheckedReconstructionError::Geometry(
            PeriodicGeometryError::InvalidTolerance
        ))
    ));
    assert!(matches!(
        reconstruct_molecules_checked(CELL, &points[..3], &mol(false), 1e-8, 10, 10),
        Err(CheckedReconstructionError::Geometry(
            PeriodicGeometryError::AtomCountMismatch
        ))
    ));
    assert!(matches!(
        reconstruct_molecules_checked(CELL, &points, &mol(false), 1e-8, 3, 10),
        Err(CheckedReconstructionError::Geometry(
            PeriodicGeometryError::Limit
        ))
    ));
}
