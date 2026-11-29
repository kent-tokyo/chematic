//! Default batch properties start empty.
use chematic_ff::MMFF94BatchProperties;

#[test]
fn default_batch_properties_are_empty() {
    let props = MMFF94BatchProperties::default();
    assert!(props.charges.is_empty());
    assert!(props.bond_dipoles.is_empty());
    assert!(props.electrostatic_matrices.is_empty());
}
