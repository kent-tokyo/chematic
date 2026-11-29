//! Canonical SMILES for charged bracket wildcard atoms.
use chematic_smiles::{canonical_smiles, parse};

#[test]
fn canonical_writer_spells_wildcard_charges() {
    for (input, expected) in [
        ("[*+2]C", "C[*+2]"),
        ("[*-2]C", "[*-2]C"),
        ("[*+]C", "[*+]C"),
        ("[13*H2-:4]C", "C[13*H2-:4]"),
        ("[*H]C", "[*H]C"),
    ] {
        let canonical = canonical_smiles(&parse(input).unwrap());
        assert_eq!(canonical, expected, "{input}");
        assert_eq!(canonical_smiles(&parse(&canonical).unwrap()), canonical);
    }
}
