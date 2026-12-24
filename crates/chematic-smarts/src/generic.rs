//! Query meaning for drawn molecules: generic query labels (`A`, `Q`, `X`,
//! `M`, … from CDXML / CTfiles, see [`chematic_core::GenericLabel`]) and a
//! literal molecule-as-query conversion that keeps them.

use chematic_core::{BondOrder, GenericLabel, Molecule, QueryLabel};

use crate::query::{AtomPrimitive, AtomQuery, BondPrimitive, BondQuery, QueryMolecule};

fn num(z: u8) -> AtomQuery {
    AtomQuery::Primitive(AtomPrimitive::AtomicNum(z))
}

fn not(q: AtomQuery) -> AtomQuery {
    AtomQuery::Not(Box::new(q))
}

fn fold(items: impl IntoIterator<Item = AtomQuery>, and: bool) -> AtomQuery {
    items
        .into_iter()
        .reduce(|a, b| {
            if and {
                AtomQuery::And(Box::new(a), Box::new(b))
            } else {
                AtomQuery::Or(Box::new(a), Box::new(b))
            }
        })
        .unwrap_or(AtomQuery::Primitive(AtomPrimitive::Wildcard))
}

/// The atom query a generic label stands for, equivalent to
/// [`GenericLabel::smarts`]: `A` = `[!#1]`, `AH` = `*`, `Q` = `[!#6;!#1]`,
/// `QH` = `[!#6]`, `X` = `[F,Cl,Br,I,At]`, `XH` = X or H, `M` = metal,
/// `MH` = metal or H.
pub fn generic_label_query(label: GenericLabel) -> AtomQuery {
    const HALOGENS: [u8; 5] = [9, 17, 35, 53, 85];
    match label {
        GenericLabel::A => not(num(1)),
        GenericLabel::AH => AtomQuery::Primitive(AtomPrimitive::Wildcard),
        GenericLabel::Q => fold([not(num(6)), not(num(1))], true),
        GenericLabel::QH => not(num(6)),
        GenericLabel::X => fold(HALOGENS.map(num), false),
        GenericLabel::XH => fold(HALOGENS.into_iter().chain([1]).map(num), false),
        GenericLabel::M | GenericLabel::MH => fold(
            (1..=118u8)
                .filter(|&z| !label.matches_atomic_number(z))
                .map(|z| not(num(z))),
            true,
        ),
    }
}

/// The atom query a CDXML query label stands for: an element list matches any
/// of its elements (or, for a "not" list, any other atom), and `G` any atom.
fn query_label_query(label: &QueryLabel) -> AtomQuery {
    match label {
        QueryLabel::Elements(list) => {
            let numbers = list.atomic_numbers().iter().copied();
            if list.is_negated() {
                fold(numbers.map(|z| not(num(z))), true)
            } else {
                fold(numbers.map(num), false)
            }
        }
        _ => AtomQuery::Primitive(AtomPrimitive::Wildcard),
    }
}

/// A literal query for `mol` as drawn: each generic-labelled wildcard becomes
/// [`generic_label_query`], an element list matches its elements, any other
/// wildcard (`*`, `G`, `R`, `R<n>`) matches any atom, and other atoms match on atomic number (plus formal charge and
/// isotope when set). Bonds match on their order; query bond orders keep
/// their meaning, wedges match single bonds, and a zero-order (hydrogen) bond
/// matches no bond, because SMARTS has no primitive for it. Aromaticity is not normalised:
/// perceive it on both sides first if a Kekulé drawing should match an
/// aromatic target.
pub fn query_from_molecule(mol: &Molecule) -> QueryMolecule {
    let mut query = QueryMolecule::new();
    for (idx, atom) in mol.atoms() {
        let q = if atom.wildcard {
            match mol.query_label(idx) {
                Some(label) => query_label_query(label),
                None => mol.generic_label(idx).map_or(
                    AtomQuery::Primitive(AtomPrimitive::Wildcard),
                    generic_label_query,
                ),
            }
        } else {
            let mut parts = vec![num(atom.element.atomic_number())];
            if atom.charge != 0 {
                parts.push(AtomQuery::Primitive(AtomPrimitive::Charge(atom.charge)));
            }
            if let Some(mass) = atom.isotope {
                parts.push(AtomQuery::Primitive(AtomPrimitive::Isotope(mass)));
            }
            fold(parts, true)
        };
        query.add_atom_with_map(q, atom.atom_map);
    }
    for (_, bond) in mol.bonds() {
        let p = |b| BondQuery::Primitive(b);
        let or = |a, b| BondQuery::Or(Box::new(p(a)), Box::new(p(b)));
        let q = match bond.order {
            BondOrder::Double => p(BondPrimitive::Double),
            BondOrder::Triple => p(BondPrimitive::Triple),
            BondOrder::Quadruple => p(BondPrimitive::Quadruple),
            BondOrder::Aromatic => p(BondPrimitive::Aromatic),
            BondOrder::Dative => p(BondPrimitive::DativeForward),
            BondOrder::QueryAny => p(BondPrimitive::Any),
            BondOrder::QuerySingleOrDouble => or(BondPrimitive::Single, BondPrimitive::Double),
            BondOrder::QuerySingleOrAromatic => or(BondPrimitive::Single, BondPrimitive::Aromatic),
            BondOrder::QueryDoubleOrAromatic => or(BondPrimitive::Double, BondPrimitive::Aromatic),
            BondOrder::Zero => BondQuery::Not(Box::new(p(BondPrimitive::Any))),
            _ => p(BondPrimitive::Single),
        };
        query.add_bond(bond.atom1.0 as usize, bond.atom2.0 as usize, q);
    }
    query
}

#[cfg(test)]
mod tests {
    use super::*;
    use chematic_core::{Atom, Element, ElementList, MoleculeBuilder};

    fn single_atom(z: u8) -> Molecule {
        let mut b = MoleculeBuilder::new();
        b.add_atom(Atom::new(Element::from_atomic_number(z).unwrap()));
        b.build()
    }

    #[test]
    fn generic_queries_agree_with_core_label_meaning_for_every_element() {
        for label in GenericLabel::ALL {
            let mut q = QueryMolecule::new();
            q.add_atom(generic_label_query(label));
            for z in 1..=118u8 {
                let target = single_atom(z);
                assert_eq!(
                    !crate::find_matches(&q, &target).is_empty(),
                    label.matches_atomic_number(z),
                    "{label:?} vs Z={z}"
                );
            }
            // And each agrees with its documented SMARTS spelling.
            let smarts = crate::parse_smarts(label.smarts()).unwrap();
            for z in [1u8, 6, 7, 8, 9, 17, 26, 29, 33, 53, 78, 85] {
                let target = single_atom(z);
                assert_eq!(
                    !crate::find_matches(&smarts, &target).is_empty(),
                    label.matches_atomic_number(z),
                    "{label:?} SMARTS vs Z={z}"
                );
            }
        }
    }

    #[test]
    fn drawn_element_lists_match_their_elements_only() {
        for (negated, hits, misses) in [(false, "CO", "CF"), (true, "CF", "CO")] {
            let mut b = MoleculeBuilder::new();
            let c = b.add_atom(Atom::new(Element::C));
            let q = b.add_atom(Atom::wildcard());
            b.add_bond(c, q, BondOrder::Single).unwrap();
            b.set_query_label(
                q,
                QueryLabel::Elements(ElementList::new(vec![7, 8], negated).unwrap()),
            );
            let query = query_from_molecule(&b.build());
            let hit = |smiles: &str| {
                let target = chematic_smiles::parse(smiles).unwrap();
                !crate::find_matches(&query, &target).is_empty()
            };
            assert!(hit(hits), "negated={negated}");
            assert!(!hit(misses), "negated={negated}");
        }
    }

    #[test]
    fn drawn_hydrogen_bond_does_not_match_a_single_bond() {
        let mut b = MoleculeBuilder::new();
        let c = b.add_atom(Atom::new(Element::C));
        let o = b.add_atom(Atom::new(Element::O));
        b.add_bond(c, o, BondOrder::Zero).unwrap();
        let query = query_from_molecule(&b.build());
        let target = chematic_smiles::parse("CO").unwrap();
        assert!(crate::find_matches(&query, &target).is_empty());
    }

    #[test]
    fn drawn_q_atom_does_not_match_carbon() {
        // C-Q drawn query: matches C-O and C-N, not C-C.
        let mut b = MoleculeBuilder::new();
        let c = b.add_atom(Atom::new(Element::C));
        let q = b.add_atom(Atom::wildcard());
        b.add_bond(c, q, BondOrder::Single).unwrap();
        b.set_generic_label(q, GenericLabel::Q);
        let query = query_from_molecule(&b.build());
        let hit = |smiles: &str| {
            let target = chematic_smiles::parse(smiles).unwrap();
            !crate::find_matches(&query, &target).is_empty()
        };
        assert!(hit("CO"));
        assert!(hit("CN"));
        assert!(!hit("CC"));
        assert!(!hit("C"));
    }
}
