//! Edge inputs for the InChI string parser: multiple bonds restored from
//! hydrogen counts, charge layers, empty layers and malformed connectivity.
use chematic_core::{AtomIdx, BondOrder};
use chematic_inchi::parse_inchi;

#[test]
fn input_without_a_layer_separator_is_rejected() {
    assert!(parse_inchi("InChI=1S").is_err());
}

#[test]
fn double_and_triple_bonds_are_restored() {
    let ethene = parse_inchi("InChI=1S/C2H4/c1-2/h1-2H2").unwrap();
    assert_eq!(
        ethene.bond(chematic_core::BondIdx(0)).order,
        BondOrder::Double
    );
    let ethyne = parse_inchi("InChI=1S/C2H2/c1-2/h1-2H").unwrap();
    assert_eq!(
        ethyne.bond(chematic_core::BondIdx(0)).order,
        BondOrder::Triple
    );
}

#[test]
fn charge_layer_charges_a_component() {
    let mol = parse_inchi("InChI=1S/CH5N/c1-2/h2H2,1H3/p+1/i1+1").unwrap();
    assert_eq!(mol.atom(AtomIdx(1)).charge, 1);
    assert_eq!(mol.atom(AtomIdx(0)).isotope, Some(13));
    let mol = parse_inchi("InChI=1S/CH3O/c1-2/h1H3/q-1").unwrap();
    assert_eq!(mol.atom(AtomIdx(1)).charge, -1);
}

#[test]
fn empty_layers_and_undefined_stereo_are_tolerated() {
    let mol = parse_inchi("InChI=1S/C2H6/c1-2/h1-2H3/q/p").unwrap();
    assert_eq!(mol.bond_count(), 1);
    let mol = parse_inchi("InChI=1S/C4H8/c1-3-4-2/h3-4H,1-2H3/b4-3?").unwrap();
    assert_eq!(mol.atom_count(), 4);
    let mol = parse_inchi("InChI=1S/C2H4O2/c1-2(3)4/h2H,1H3,(H,3,4)/t2?").unwrap();
    assert_eq!(mol.atom_count(), 4);
}

#[test]
fn bonds_to_unknown_atom_numbers_are_rejected() {
    assert!(parse_inchi("InChI=1S/C2H6/c1-9/h1-2H3").is_err());
    assert!(parse_inchi("InChI=1S/C2H6/c1(9)2/h1-2H3").is_err());
    assert!(parse_inchi("InChI=1S/C2H6/c1=2/h1-2H3").is_err());
}
