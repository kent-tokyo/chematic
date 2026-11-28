//! Contracts for the geometry-based MMFF94 charge model on heteroatoms and
//! ammonium, and for UFF force fields that have no terms.

use chematic_ff::rdkit_uff::{RdkitUffField, RdkitUffInterruptibleOptimization};
use chematic_ff::{AssignError, mmff94_charges_3d};

fn linear_coords(n: usize) -> Vec<(f64, f64, f64)> {
    (0..n).map(|i| (1.5 * i as f64, 0.0, 0.0)).collect()
}

#[test]
fn charges_3d_reject_a_coordinate_count_mismatch() {
    let mol = chematic_smiles::parse("CC").unwrap();
    let err = mmff94_charges_3d(&mol, &[(0.0, 0.0, 0.0)]).unwrap_err();
    assert!(matches!(err, AssignError::CoordinateMismatch));
    assert_eq!(err.to_string(), "Coordinate count mismatch with atom count");
}

#[test]
fn charges_3d_polarize_heteroatom_bonds() {
    for (smiles, hetero) in [
        ("CF", 1),
        ("CCl", 1),
        ("CBr", 1),
        ("CI", 1),
        ("CS", 1),
        ("CP", 1),
    ] {
        let mol = chematic_smiles::parse(smiles).unwrap();
        let q = mmff94_charges_3d(&mol, &linear_coords(mol.atom_count()))
            .unwrap_or_else(|e| panic!("{smiles}: {e}"));
        assert_eq!(q.len(), mol.atom_count(), "{smiles}");
        assert!(q.iter().all(|v| v.is_finite()), "{smiles}: {q:?}");
        assert_ne!(q[0], q[hetero], "{smiles}: {q:?}");
    }
}

#[test]
fn charges_3d_spread_ammonium_charge_over_explicit_hydrogens() {
    let mol = chematic_smiles::parse("[H][N+]([H])([H])C").unwrap();
    let q = mmff94_charges_3d(&mol, &linear_coords(mol.atom_count())).unwrap();
    assert_eq!(q.len(), 5);
    assert!(q.iter().all(|v| v.is_finite()), "{q:?}");
}

#[test]
fn uff_field_without_terms_is_a_no_op() {
    let mol = chematic_smiles::parse("[Ne]").unwrap();
    let field = RdkitUffField::new(&mol, &[[0.0, 0.0, 0.0]], 10.0, true);
    let mut pos = vec![0.0, 0.0, 0.0];
    assert_eq!(field.optimize(&mut pos, 10), (0, 0.0));
    assert_eq!(
        field.optimize_interruptible(&mut pos, 10, || true),
        RdkitUffInterruptibleOptimization::Interrupted {
            completed_iterations: 0,
            energy_at_position: None,
        }
    );
    assert_eq!(
        field.optimize_interruptible(&mut pos, 10, || false),
        RdkitUffInterruptibleOptimization::Finished {
            status: 0,
            energy: 0.0,
            iterations: 0,
        }
    );
}
