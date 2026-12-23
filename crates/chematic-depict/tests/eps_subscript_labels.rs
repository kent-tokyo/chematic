//! EPS labels carry hydrogen counts as ASCII digits, not Unicode subscripts.

use chematic_depict::depict_eps;

#[test]
fn hydrogen_counts_are_written_as_ascii_digits() {
    for (smiles, expected) in [
        ("[LaH10]", "H10"),
        ("[WH6]", "H6"),
        ("[ReH7]", "H7"),
        ("[OsH8]", "H8"),
        ("[ReH9]", "H9"),
    ] {
        let mol = chematic_smiles::parse(smiles).unwrap();
        let eps = depict_eps(&mol);
        assert!(eps.contains(expected), "{smiles}: {eps}");
        assert!(!eps.chars().any(|c| ('₀'..='₉').contains(&c)), "{smiles}");
    }
}
