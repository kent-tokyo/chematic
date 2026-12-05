#![cfg(feature = "native-inchi")]
use chematic_inchi::standard_inchi;
use chematic_smiles::parse;

#[test]
fn pyridine_like_nitrogen_with_explicit_single_ring_bond() {
    for (smiles, expected) in [
        ("c1cc-ncc1", "InChI=1S/C5H5N/c1-2-4-6-5-3-1/h1-5H"),
        ("n1-ccccc1", "InChI=1S/C5H5N/c1-2-4-6-5-3-1/h1-5H"),
        ("c1ccc-nc1", "InChI=1S/C5H5N/c1-2-4-6-5-3-1/h1-5H"),
        ("c1cc-pcc1", "InChI=1S/C5H5P/c1-2-4-6-5-3-1/h1-5H"),
        (
            "CCCN(CCC)c1cc(C)-nc(N(CC)c2ccc(C(C)C)cc2Br)n1",
            "InChI=1S/C22H33BrN4/c1-7-12-26(13-8-2)21-14-17(6)24-22(25-21)27(9-3)20-11-10-18(16(4)5)15-19(20)23/h10-11,14-16H,7-9,12-13H2,1-6H3",
        ),
        (
            "c1cc[c](CC(N(C)Cc2cc(-c3occn3)ccc2-c2c(S(Nc3o-nc(C)c3C)(=O)=O)cccc2)=O)cc1",
            "InChI=1S/C30H28N4O5S/c1-20-21(2)32-39-29(20)33-40(36,37)27-12-8-7-11-26(27)25-14-13-23(30-31-15-16-38-30)18-24(25)19-34(3)28(35)17-22-9-5-4-6-10-22/h4-16,18,33H,17,19H2,1-3H3",
        ),
        ("Cn1cccc1", "InChI=1S/C5H7N/c1-6-4-2-3-5-6/h2-5H,1H3"),
        (
            "n1(-c2ccccc2)cccc1",
            "InChI=1S/C10H9N/c1-2-6-10(7-3-1)11-8-4-5-9-11/h1-9H",
        ),
        (
            "Cn1c(=O)c2c(ncn2C)n(C)c1=O",
            "InChI=1S/C8H10N4O2/c1-10-4-9-6-5(10)7(13)12(3)8(14)11(6)2/h4H,1-3H3",
        ),
        ("c1cc[nH]c1", "InChI=1S/C4H5N/c1-2-4-5-3-1/h1-5H"),
        (
            "C[n+]1ccccc1",
            "InChI=1S/C6H8N/c1-7-5-3-2-4-6-7/h2-6H,1H3/q+1",
        ),
        ("[nH+]1ccccc1", "InChI=1S/C5H5N/c1-2-4-6-5-3-1/h1-5H/p+1"),
        ("n1ccccc1", "InChI=1S/C5H5N/c1-2-4-6-5-3-1/h1-5H"),
    ] {
        assert_eq!(
            standard_inchi(&parse(smiles).unwrap()).unwrap(),
            expected,
            "{smiles}"
        );
    }
}

#[test]
fn two_neighbor_ring_nitrogen_is_not_a_third_substituent() {
    use chematic_core::{Atom, BondOrder, Element, MoleculeBuilder, atom_must_be_matched};

    let ring = parse("c1cc-ncc1").unwrap();
    let (n, _) = ring.atoms().find(|(_, a)| a.element == Element::N).unwrap();
    assert!(atom_must_be_matched(&ring, n));
    let donor = parse("Cn1cccc1").unwrap();
    let (n, _) = donor
        .atoms()
        .find(|(_, a)| a.element == Element::N)
        .unwrap();
    assert!(!atom_must_be_matched(&donor, n));

    // A non-aromatic double bond or a bond to an aliphatic substituent is
    // outside the newly accepted pattern and keeps the previous behavior.
    for (other, order) in [
        (Element::O, BondOrder::Double),
        (Element::C, BondOrder::Single),
    ] {
        let mut b = MoleculeBuilder::new();
        let n = b.add_atom(Atom::aromatic(Element::N));
        let ring_neighbor = b.add_atom(Atom::aromatic(Element::C));
        let substituent = b.add_atom(Atom::organic(other));
        b.add_bond(n, ring_neighbor, BondOrder::Aromatic).unwrap();
        b.add_bond(n, substituent, order).unwrap();
        assert!(!atom_must_be_matched(&b.build(), n));
    }
}
