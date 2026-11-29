//! Edge inputs for the InChI string parser: multiple bonds, charge
//! layers, empty groups and tolerated unknown connectivity characters.
use chematic_inchi::parse_inchi;

#[test]
fn input_without_a_layer_separator_is_rejected() {
    assert!(parse_inchi("InChI=1S").is_err());
}

#[test]
fn double_and_triple_bond_connectivity() {
    let ethene = parse_inchi("InChI=1S/C2H4/c1=2/h1-2H2").unwrap();
    assert_eq!(ethene.bond_count(), 1);
    let ethyne = parse_inchi("InChI=1S/C2H2/c1#2/h1-2H").unwrap();
    assert_eq!(ethyne.bond_count(), 1);
}

#[test]
fn charge_layer_applies_to_single_atoms_and_ranges() {
    let mol = parse_inchi("InChI=1S/CH4N/c1-2/h2H3,1H/q,2+1,x/i1+1").unwrap();
    assert_eq!(mol.atom(chematic_core::AtomIdx(1)).charge, 1);
    let mol = parse_inchi("InChI=1S/C2H6/c1-2/h1-2H3/q1-2-1").unwrap();
    assert_eq!(mol.atom(chematic_core::AtomIdx(0)).charge, -1);
}

#[test]
fn empty_groups_and_unknown_characters_are_skipped() {
    let mol = parse_inchi("InChI=1S/C2H6/c1-2x/h,1-2H3,").unwrap();
    assert_eq!(mol.bond_count(), 1);
    let mol = parse_inchi("InChI=1S/C4H8/c1-3-4-2/h3-4H,1-2H3/b4-3+,").unwrap();
    assert_eq!(mol.atom_count(), 4);
    let mol = parse_inchi("InChI=1S/C2H4O2/c1-2(3)4/h2H,1H3/t2+,/m1/s1").unwrap();
    assert_eq!(mol.atom_count(), 4);
}

#[test]
fn bonds_to_unknown_atom_numbers_are_rejected() {
    assert!(parse_inchi("InChI=1S/C2H6/c1=9/h1-2H3").is_err());
    assert!(parse_inchi("InChI=1S/C2H6/c1(9)2/h1-2H3").is_err());
}
