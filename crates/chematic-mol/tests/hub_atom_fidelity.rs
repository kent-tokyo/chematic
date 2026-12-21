//! What a conversion writes about each atom must survive reading it back:
//! dummy atoms, radicals, charges and aromatic N-H.

use chematic_mol::{HubOptions, hub_convert};

fn round_trip(smiles: &str, format: &str) -> String {
    let o = HubOptions::default();
    let written = hub_convert(smiles, "smi", format, &o)
        .unwrap_or_else(|e| panic!("{smiles} -> {format}: {e}"));
    let back = hub_convert(&written, format, "smi", &o)
        .unwrap_or_else(|e| panic!("{smiles} <- {format}: {e}\n{written}"));
    back.split_whitespace().next().unwrap_or("").to_string()
}

#[track_caller]
fn keeps(smiles: &str, formats: &[&str]) {
    let want = hub_convert(smiles, "smi", "smi", &HubOptions::default()).unwrap();
    let want = want.split_whitespace().next().unwrap();
    for format in formats {
        assert_eq!(
            round_trip(smiles, format),
            want,
            "{smiles} through {format}"
        );
    }
}

#[test]
fn dummy_atoms_survive() {
    for smiles in ["*CC", "*c1ccccc1"] {
        keeps(
            smiles,
            &["cjson", "cml", "mrv", "ket", "cdxml", "cdx", "sdf"],
        );
    }
}

#[test]
fn formats_without_a_dummy_atom_refuse_it() {
    for format in ["ct", "cof", "cif", "xed", "cac", "mna", "mpd", "paint"] {
        let error = hub_convert("*CC", "smi", format, &HubOptions::default()).unwrap_err();
        assert!(error.to_string().contains("dummy"), "{format}: {error}");
    }
}

#[test]
#[cfg(feature = "native-inchi")]
fn inchi_refuses_a_dummy_atom() {
    for format in ["inchi", "inchikey", "k"] {
        assert!(
            hub_convert("*CC", "smi", format, &HubOptions::default()).is_err(),
            "{format}"
        );
    }
}

#[test]
fn radicals_survive_where_the_format_states_them() {
    for smiles in ["C[CH2]", "[CH3]", "CC[O]", "C[CH]C", "[CH2]"] {
        keeps(smiles, &["mrv", "ket", "cml", "sdf", "cdxml"]);
    }
}

#[test]
fn charges_and_pyrrole_nitrogen_survive() {
    keeps("C[NH3+]", &["cjson", "cml", "mrv", "ket", "cof", "sdf"]);
    for smiles in ["c1cc[nH]c1", "c1c[nH]c2ccccc12"] {
        keeps(smiles, &["cjson", "cml", "mrv", "ket", "cof", "sdf", "ct"]);
    }
}

#[test]
fn ket_r_group_labels_are_dummy_atoms() {
    let ket = r#"{"atoms":[{"label":"R1","location":[0,0,0]},{"label":"C","location":[1,0,0]}],
        "bonds":[{"type":1,"atoms":[0,1]}]}"#;
    let smiles = hub_convert(ket, "ket", "smi", &HubOptions::default()).unwrap();
    assert!(smiles.contains('*'), "{smiles}");
}
