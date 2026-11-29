//! The InChI reader refuses `/q` charge specs whose charge value or atom range
//! end is not a number.
use chematic_inchi::{InchiParseError, parse_inchi};

#[test]
fn malformed_charge_values_and_range_ends_are_unsupported() {
    for (input, reason) in [
        ("InChI=1S/C2H6/c1-2/h1-2H3/q1-x", "invalid charge value"),
        ("InChI=1S/C2H6/c1-2/h1-2H3/q1-x+1", "invalid atom range"),
    ] {
        let Err(error) = parse_inchi(input) else {
            panic!("{input} must be refused");
        };
        assert_eq!(
            error,
            InchiParseError::Unsupported(reason.into()),
            "{input}"
        );
    }
}
