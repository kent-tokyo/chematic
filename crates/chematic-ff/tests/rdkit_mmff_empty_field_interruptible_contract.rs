//! An MMFF field with every term disabled has nothing to optimise: the
//! interruptible optimiser reports either an immediate cancellation or a
//! finished zero-energy result.
use chematic_ff::rdkit_mmff::{MmffVariant, RdkitMmffField, RdkitMmffInterruptibleOptimization};

#[test]
fn empty_fields_finish_or_cancel_immediately() {
    let mol = chematic_smiles::parse("CO").unwrap();
    let mol = chematic_chem::add_hydrogens(&mol);
    let coords: Vec<[f64; 3]> = (0..mol.atom_count())
        .map(|i| [i as f64 * 1.1, (i % 2) as f64, 0.0])
        .collect();
    let field =
        RdkitMmffField::with_terms(&mol, &coords, MmffVariant::Mmff94, 100.0, true, [false; 7])
            .unwrap();
    let mut pos: Vec<f64> = coords.iter().flatten().copied().collect();
    assert_eq!(
        field.optimize_interruptible(&mut pos, 100, || true),
        RdkitMmffInterruptibleOptimization::Interrupted {
            completed_iterations: 0,
            energy_at_position: None,
        }
    );
    match field.optimize_interruptible(&mut pos, 100, || false) {
        RdkitMmffInterruptibleOptimization::Finished(result) => {
            assert_eq!((result.status, result.iterations), (0, 0));
            assert_eq!(result.energy, 0.0);
        }
        other => panic!("{other:?}"),
    }
}
