//! Identifiers built with an explicit kind.

use chematic_resolver::Identifier;

#[test]
fn explicit_kinds_accept_only_their_own_values() {
    for (kind, value) in [
        ("auto", "ethanol"),
        ("name", "Ethanol"),
        ("cas", "64-17-5"),
        ("inchikey", "LFQSCWFLJHTTHZ-UHFFFAOYSA-N"),
        ("inchi", "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3"),
        ("smiles", "CCO"),
        ("cid", "702"),
    ] {
        assert!(Identifier::with_kind(kind, value).is_some(), "{kind}");
    }
    for (kind, value) in [
        ("cas", "64-17-4"),
        ("inchikey", "short"),
        ("inchi", "1S/C2H6O"),
        ("smiles", " "),
        ("cid", "ethanol"),
        ("colour", "blue"),
    ] {
        assert!(Identifier::with_kind(kind, value).is_none(), "{kind}");
    }
}
