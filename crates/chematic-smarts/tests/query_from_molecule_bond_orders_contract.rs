//! `query_from_molecule` turns each drawn bond order (including query bond
//! orders) and each drawn charge or isotope into the matching query primitive;
//! malformed `{lo-hi}` ranges are refused and out-of-range charge ranges match
//! nothing.

use chematic_core::{Atom, BondOrder, Element, MoleculeBuilder};
use chematic_smarts::{find_matches, query_from_molecule};

fn smiles(s: &str) -> chematic_core::Molecule {
    chematic_smiles::parse(s).unwrap_or_else(|e| panic!("{s}: {e:?}"))
}

fn hits(query: &chematic_core::Molecule, target: &str) -> bool {
    !find_matches(&query_from_molecule(query), &smiles(target)).is_empty()
}

fn pair(order: BondOrder) -> chematic_core::Molecule {
    let mut b = MoleculeBuilder::new();
    let x = b.add_atom(Atom::new(Element::C));
    let y = b.add_atom(Atom::new(Element::C));
    b.add_bond(x, y, order).unwrap();
    b.build()
}

#[test]
fn drawn_bond_orders_match_only_their_own_order() {
    assert!(hits(&pair(BondOrder::Double), "C=C"));
    assert!(!hits(&pair(BondOrder::Double), "CC"));
    assert!(hits(&pair(BondOrder::Triple), "C#C"));
    assert!(!hits(&pair(BondOrder::Triple), "C=C"));
    assert!(!hits(&pair(BondOrder::Quadruple), "C=C"));
    assert!(!hits(&pair(BondOrder::Aromatic), "CC"));
    assert!(!hits(&pair(BondOrder::Dative), "CC"));
}

#[test]
fn query_bond_orders_keep_their_alternatives() {
    assert!(hits(&pair(BondOrder::QueryAny), "C#C"));
    let single_or_double = pair(BondOrder::QuerySingleOrDouble);
    assert!(hits(&single_or_double, "CC") && hits(&single_or_double, "C=C"));
    assert!(!hits(&single_or_double, "C#C"));
    let single_or_aromatic = pair(BondOrder::QuerySingleOrAromatic);
    assert!(hits(&single_or_aromatic, "CC"));
    assert!(!hits(&single_or_aromatic, "C=C"));
    let double_or_aromatic = pair(BondOrder::QueryDoubleOrAromatic);
    assert!(hits(&double_or_aromatic, "C=C"));
    assert!(!hits(&double_or_aromatic, "CC"));
}

#[test]
fn drawn_charge_and_isotope_are_required() {
    let charged = smiles("[NH4+]");
    assert!(hits(&charged, "C[NH3+]"));
    assert!(!hits(&charged, "CN"));
    let labelled = smiles("[13CH4]");
    assert!(hits(&labelled, "[13CH3]O"));
    assert!(!hits(&labelled, "CO"));
}

#[test]
fn malformed_count_ranges_are_refused() {
    for bad in ["[D{-}]", "[D{1-2]", "[D{1-2x]"] {
        assert!(chematic_smarts::parse_smarts(bad).is_err(), "{bad}");
    }
}

#[test]
fn charge_range_beyond_i8_matches_nothing() {
    let q = chematic_smarts::parse_smarts("[+{200-}]").unwrap();
    assert!(find_matches(&q, &smiles("[NH4+]")).is_empty());
    assert!(find_matches(&q, &smiles("C")).is_empty());
}
