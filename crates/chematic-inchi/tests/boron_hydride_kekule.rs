#![cfg(feature = "native-inchi")]

use chematic_inchi::standard_inchi;
use chematic_smiles::parse;

#[test]
fn boron_hydride_five_membered_rings_match_reference() {
    for (smiles, expected) in [
        (
            "c1ccc2c(c1)[bH]c1ccccc12",
            "InChI=1S/C12H9B/c1-3-7-11-9(5-1)10-6-2-4-8-12(10)13-11/h1-8,13H",
        ),
        ("[bH]1cccc1", "InChI=1S/C4H5B/c1-2-4-5-3-1/h1-5H"),
        ("[H]b1cccc1", "InChI=1S/C4H5B/c1-2-4-5-3-1/h1-5H"),
        ("[2H]b1cccc1", "InChI=1S/C4H5B/c1-2-4-5-3-1/h1-5H/i5D"),
        ("[bH2-]1cccc1", "InChI=1S/C4H6B/c1-2-4-5-3-1/h1-4H,5H2/q-1"),
        ("[bH]1cncc1", "InChI=1S/C3H4BN/c1-2-5-3-4-1/h1-4H"),
        ("[bH]1nccc1", "InChI=1S/C3H4BN/c1-2-4-5-3-1/h1-4H"),
    ] {
        let mol = parse(smiles).unwrap();
        assert_eq!(standard_inchi(&mol).unwrap(), expected, "{smiles}");
    }
}

#[test]
fn boron_without_saturating_hydrogen_remains_a_match_candidate() {
    let mol = parse("b1ccccc1").unwrap();
    let (idx, _) = mol
        .atoms()
        .find(|(_, atom)| atom.element.atomic_number() == 5)
        .unwrap();
    assert!(chematic_core::atom_must_be_matched(&mol, idx));
    assert_eq!(
        standard_inchi(&mol).unwrap(),
        "InChI=1S/C5H5B/c1-2-4-6-5-3-1/h1-5H"
    );
}

#[test]
fn hydrogen_isotopes_and_anions_do_not_occupy_a_double_bond_slot() {
    for smiles in ["[bH]1cccc1", "[H]b1cccc1", "[2H]b1cccc1", "[bH2-]1cccc1"] {
        let mol = parse(smiles).unwrap();
        let (idx, _) = mol
            .atoms()
            .find(|(_, atom)| atom.element.atomic_number() == 5)
            .unwrap();
        assert!(!chematic_core::atom_must_be_matched(&mol, idx), "{smiles}");
        let bonds = chematic_core::kekulize(&mol).unwrap();
        assert!(
            mol.neighbors(idx).all(|(_, bond)| bonds
                .get(&bond)
                .is_none_or(|order| *order == chematic_core::BondOrder::Single)),
            "{smiles}"
        );
    }
}
