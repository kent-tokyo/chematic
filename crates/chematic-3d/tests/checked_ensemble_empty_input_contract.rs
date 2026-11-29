//! Optimising an empty ensemble yields empty diagnostics without building
//! a force field.
use chematic_3d::rdkit_embed::optimize_embedded_checked_diagnostics;

#[test]
fn empty_ensembles_produce_empty_diagnostics() {
    let mol = chematic_chem::add_hydrogens(&chematic_smiles::parse("CCO").unwrap());
    let diagnostics = optimize_embedded_checked_diagnostics(&mol, Vec::new(), 200, 200).unwrap();
    assert!(diagnostics.conformers.is_empty());
    assert_eq!(diagnostics.embedded, 0);
    assert!(diagnostics.force_field_error.is_none());
    assert!(diagnostics.stereo_violated.is_none());
    assert!(diagnostics.stereo_unevaluable.is_none());
    assert!(diagnostics.invalid_coordinates.is_none());
}
