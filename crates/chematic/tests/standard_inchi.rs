//! Standard InChIKey through the facade crate (feature `native-inchi`).

use chematic::inchi::{standard_inchi, standard_inchi_key};

fn key(smiles: &str) -> String {
    let mol = chematic::smiles::parse(smiles).unwrap();
    standard_inchi_key(&standard_inchi(&mol).unwrap()).unwrap()
}

#[test]
fn ethanol_has_its_standard_key() {
    assert_eq!(key("CCO"), "LFQSCWFLJHTTHZ-UHFFFAOYSA-N");
}

#[test]
fn caffeine_key_does_not_depend_on_the_spelling() {
    let expected = "RYYVLZVUVIJVGH-UHFFFAOYSA-N";
    assert_eq!(key("Cn1cnc2c1c(=O)n(C)c(=O)n2C"), expected);
    assert_eq!(key("CN1C=NC2=C1C(=O)N(C)C(=O)N2C"), expected);
}
