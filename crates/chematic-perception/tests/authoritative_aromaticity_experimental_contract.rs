//! The opt-in authoritative aromaticity surface perceives a Kekulé benzene.
use chematic_perception::apply_aromaticity_authoritative_experimental;

#[test]
fn authoritative_experimental_aromaticity_marks_kekule_benzene() {
    let mol = chematic_smiles::parse("C1=CC=CC=C1").unwrap();
    let out = apply_aromaticity_authoritative_experimental(&mol);
    assert!(out.atoms().all(|(_, a)| a.aromatic));
}
