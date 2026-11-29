use chematic_smiles::{parse, rdkit_cleanup_canonical_smiles};

/// Lithium amide inputs keep an unsanitized fallback when the cleanup
/// sanitizer refuses another fragment.
#[test]
fn lithium_amide_inputs_fall_back_to_the_unsanitized_writer() {
    let written =
        rdkit_cleanup_canonical_smiles(&parse("[Li+]C.C[N-]C.CC(C)(C)(C)(C)C").unwrap()).unwrap();
    assert!(
        written.contains("[Li+]") && written.contains("[N-]"),
        "{written}"
    );
    let ring = rdkit_cleanup_canonical_smiles(&parse("[Li+]1[N-]CC1").unwrap()).unwrap();
    assert!(ring.contains("[Li+]1") && ring.contains("[N-]1"), "{ring}");
}
