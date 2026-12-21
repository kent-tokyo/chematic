//! `key::approximate_inchi_key` accepts strings without a layer separator and strings
//! with a single layer, hashing whatever content is present.

use chematic_inchi::key::approximate_inchi_key;

#[test]
fn inchi_key_without_separator_is_well_formed() {
    let key = approximate_inchi_key("C2H6");
    assert_eq!(key.len(), 27);
    assert_eq!(key.matches('-').count(), 2);
}

#[test]
fn inchi_key_with_single_layer_is_well_formed() {
    let key = approximate_inchi_key("InChI=1S/CH4");
    assert_eq!(key.len(), 27);
    assert_ne!(key, approximate_inchi_key("InChI=1S/C2H6"));
}
