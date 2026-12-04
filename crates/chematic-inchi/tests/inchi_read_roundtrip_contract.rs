//! Reading an InChI and writing it back with the IUPAC library gives the
//! same InChI, stereo included.
//!
//! `fixtures/inchi_read_roundtrip.inchi`: 1,500 standard InChIs (RDKit
//! 2026.09.2 `MolToInchi` of ChEMBL and NCI SMILES) sampled so every mix of
//! stereo, charge, proton, multi-component, mobile-H and isotope layers is
//! present. All 9,990 InChIs they were drawn from round-trip.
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

/// Salts and cations that did not round-trip before 1.2.13: hydroxides of a
/// metal salt (two waters each give one proton), an anthranilate N-anion
/// next to its carboxylate, and cations whose charge InChI keeps on a ring
/// N or O (acriflavine, Nile blue), including a pyridinium whose mobile-H
/// group also spans an O, and two phenazinium dyes sharing a `/p+2`.
#[test]
fn salts_and_ring_onium_cations_write_back_the_same_inchi() {
    for inchi in [
        "InChI=1S/2C2H2O4.Cu.2H2O/c2*3-1(4)2(5)6;;;/h2*(H,3,4)(H,5,6);;2*1H2/q;;+6;;/p-6",
        "InChI=1S/2C3H5O3.2H2O.Ti/c2*1-2(4)3(5)6;;;/h2*2H,1H3,(H,5,6);2*1H2;/q2*-1;;;+6/p-4",
        "InChI=1S/2C7H6NO2.Cu/c2*8-6-4-2-1-3-5(6)7(9)10;/h2*1-4,8H,(H,9,10);/q2*-1;+4/p-2",
        "InChI=1S/C14H13N3/c1-17-13-7-11(15)4-2-9(13)6-10-3-5-12(16)8-14(10)17/h2-8H,1H3,(H3,15,16)/p+1",
        "InChI=1S/C13H15N7O/c14-11-7-6-10(13(15)20(11)8-12(21)17-16)19-18-9-4-2-1-3-5-9/h1-7H,8H2,(H6,14,15,16,17,18,19,21)/p+1",
        "InChI=1S/C42H32N6.C36H27N5/c1-6-16-30(17-7-1)43-35-26-39-41(28-37(35)45-32-20-10-3-11-21-32)48(34-24-14-5-15-25-34)42-29-38(46-33-22-12-4-13-23-33)36(27-40(42)47-39)44-31-18-8-2-9-19-31;1-5-13-26(14-6-1)37-29-21-22-31-35(23-29)41(30-19-11-4-12-20-30)36-25-33(39-28-17-9-3-10-18-28)32(24-34(36)40-31)38-27-15-7-2-8-16-27/h1-29H,(H3,43,44,45,46,47);1-25H,(H2,37,38,39,40)/p+2",
        "InChI=1S/C20H20N3O.H2O4S/c1-3-23(4-2)13-9-10-17-18(11-13)24-19-12-16(21)14-7-5-6-8-15(14)20(19)22-17;1-5(2,3)4/h5-12H,3-4,21H2,1-2H3;(H2,1,2,3,4)/q+1;/p-1",
    ] {
        let back = parse_inchi(inchi).map(|m| standard_inchi(&m));
        assert_eq!(back.ok().and_then(Result::ok).as_deref(), Some(inchi));
    }
}
