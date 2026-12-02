//! The InChI reader refuses `/q` and `/p` values that are not signed
//! integers.
use chematic_inchi::{InchiParseError, parse_inchi};

#[test]
fn malformed_charge_values_are_unsupported() {
    for input in [
        "InChI=1S/C2H6/c1-2/h1-2H3/q1-x",
        "InChI=1S/C2H6/c1-2/h1-2H3/q+x",
        "InChI=1S/C2H6/c1-2/h1-2H3/p1",
    ] {
        let Err(error) = parse_inchi(input) else {
            panic!("{input} must be refused");
        };
        assert_eq!(
            error,
            InchiParseError::Unsupported("invalid charge layer".into()),
            "{input}"
        );
    }
}
