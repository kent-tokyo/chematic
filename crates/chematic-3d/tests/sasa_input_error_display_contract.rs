//! The checked SASA atom limit renders its bound.
use chematic_3d::SasaInputError;

#[test]
fn sasa_atom_limit_renders_its_bound() {
    assert!(SasaInputError::AtomLimit.to_string().contains("2048"));
}
