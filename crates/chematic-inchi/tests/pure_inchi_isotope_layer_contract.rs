//! The pure-Rust InChI approximation appends an `/i` isotope layer for
//! labelled heavy atoms and omits it for unlabelled molecules.
use chematic_inchi::approximate_inchi;

#[test]
fn labelled_heavy_atoms_get_an_isotope_layer() {
    let labelled = approximate_inchi(&chematic_smiles::parse("[13CH3]C[18OH]").unwrap());
    let layer = labelled.rsplit("/i").next().unwrap();
    assert!(labelled.contains("/i"), "{labelled}");
    assert!(layer.contains("+13") && layer.contains("+18"), "{labelled}");
    assert!(!approximate_inchi(&chematic_smiles::parse("CCO").unwrap()).contains("/i"));
}
