//! Reading an InChI and writing it back with the IUPAC library gives the
//! same InChI, stereo included.
//!
//! `fixtures/inchi_read_roundtrip.inchi`: 1,500 standard InChIs (RDKit
//! 2026.09.2 `MolToInchi` of ChEMBL and NCI SMILES) sampled so every mix of
//! stereo, charge, proton, multi-component, mobile-H and isotope layers is
//! present. On the 9,990 InChIs they were drawn from, 9,983 round-trip;
//! the other seven are metal salts whose charge split the reader does not
//! reproduce.
#![cfg(feature = "native-inchi")]

use chematic_inchi::{parse_inchi, standard_inchi};

#[test]
fn restored_structures_write_back_the_same_inchi() {
    let fixture = include_str!("fixtures/inchi_read_roundtrip.inchi");
    let mut failures = Vec::new();
    for inchi in fixture.lines() {
        let back = parse_inchi(inchi)
            .map_err(|e| e.to_string())
            .and_then(|m| standard_inchi(&m).map_err(|e| e.to_string()));
        if back.as_deref() != Ok(inchi) {
            failures.push(format!("{inchi}\n  {back:?}"));
        }
    }
    assert_eq!(fixture.lines().count(), 1500);
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}
