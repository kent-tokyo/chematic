//! Values a target atom or bond has for a query term's property, the term
//! rewritten to that value, and plain-language descriptions of terms.
//!
//! Every value is computed the way the matcher evaluates the primitive
//! (same hydrogen, valence, ring and hybridization helpers), so the
//! rewritten term is the one the matcher accepts at that atom.

use std::cell::OnceCell;
use std::sync::Arc;

use chematic_core::{AtomIdx, BondIdx, BondOrder, Chirality, Molecule, implicit_hcount};
use chematic_perception::RingSet;

use crate::match_vf2::{
    effective_atomic_number, hetero_neighbor_count, smarts_total_hcount, smarts_total_valence,
};
use crate::query::{AtomPrimitive, AtomQuery, BondPrimitive, BondQuery};
use crate::smarts_writer::{atom_query_to_smarts, bond_query_to_smarts};

pub(super) struct TargetFacts<'a> {
    mol: &'a Molecule,
    rings: OnceCell<Arc<RingSet>>,
    hybridization: OnceCell<Arc<crate::hybridization::LazyFacts>>,
}

/// The first primitive leaf of a term (what its property is about).
fn first_primitive(q: &AtomQuery) -> Option<&AtomPrimitive> {
    match q {
        AtomQuery::Primitive(AtomPrimitive::Wildcard) => None,
        AtomQuery::Primitive(p) => Some(p),
        AtomQuery::Not(a) => first_primitive(a),
        AtomQuery::And(a, b) | AtomQuery::Or(a, b) => {
            first_primitive(a).or_else(|| first_primitive(b))
        }
    }
}

fn first_bond_primitive(q: &BondQuery) -> Option<&BondPrimitive> {
    match q {
        BondQuery::Any => None,
        BondQuery::Primitive(p) => Some(p),
        BondQuery::Not(a) => first_bond_primitive(a),
        BondQuery::And(a, b) | BondQuery::Or(a, b) => {
            first_bond_primitive(a).or_else(|| first_bond_primitive(b))
        }
    }
}

impl<'a> TargetFacts<'a> {
    pub(super) fn new(mol: &'a Molecule) -> Self {
        Self {
            mol,
            rings: OnceCell::new(),
            hybridization: OnceCell::new(),
        }
    }

    fn rings(&self) -> &RingSet {
        self.rings
            .get_or_init(|| chematic_perception::find_sssr_shared(self.mol))
    }

    fn ring_sizes(&self, idx: AtomIdx) -> Vec<usize> {
        let mut sizes: Vec<usize> = self
            .rings()
            .rings()
            .iter()
            .filter(|r| r.contains(&idx))
            .map(Vec::len)
            .collect();
        sizes.sort_unstable();
        sizes
    }

    fn in_ring(&self, idx: AtomIdx) -> bool {
        chematic_perception::ring_atom_flags(self.mol)
            .get(idx.0 as usize)
            .copied()
            .unwrap_or(false)
    }

    fn ring_bond_count(&self, idx: AtomIdx) -> usize {
        self.mol
            .neighbors(idx)
            .filter(|(nb, _)| {
                self.rings()
                    .rings()
                    .iter()
                    .any(|r| r.contains(&idx) && r.contains(nb))
            })
            .count()
    }

    fn hybridization(&self, idx: AtomIdx) -> Option<u8> {
        let lazy = self
            .hybridization
            .get_or_init(|| crate::hybridization::lazy_facts(self.mol));
        crate::hybridization::hybridization_from(self.mol, lazy, idx)
    }

    pub(super) fn bond_between(&self, a: usize, b: usize) -> Option<usize> {
        self.mol
            .bond_between(AtomIdx(a as u32), AtomIdx(b as u32))
            .map(|(idx, _)| idx.0 as usize)
    }

    /// The target atom's value for the term's property.
    pub(super) fn atom_value(&self, term: &AtomQuery, t: usize) -> String {
        let idx = AtomIdx(t as u32);
        let atom = self.mol.atom(idx);
        let Some(p) = first_primitive(term) else {
            return "any atom".into();
        };
        match p {
            AtomPrimitive::AtomicNum(_) | AtomPrimitive::Symbol(_) => {
                if atom.wildcard {
                    "* (dummy atom)".into()
                } else {
                    atom.element.symbol().to_string()
                }
            }
            AtomPrimitive::Aromatic(_) => if atom.aromatic {
                "aromatic"
            } else {
                "aliphatic"
            }
            .into(),
            AtomPrimitive::Charge(_) => format!("charge {:+}", atom.charge),
            AtomPrimitive::HCount(_) => format!("H{}", smarts_total_hcount(self.mol, idx)),
            AtomPrimitive::ImplicitHCount(_) => format!("h{}", implicit_hcount(self.mol, idx)),
            AtomPrimitive::Degree(_) => format!("D{}", self.mol.neighbors(idx).count()),
            AtomPrimitive::TotalConnectivity(_) => format!(
                "X{}",
                self.mol.neighbors(idx).count() + usize::from(implicit_hcount(self.mol, idx))
            ),
            AtomPrimitive::HeavyDegree(_) => format!("d{}", self.heavy_degree(idx)),
            AtomPrimitive::RingMembership(_) => if self.in_ring(idx) {
                "ring atom"
            } else {
                "not in a ring"
            }
            .into(),
            AtomPrimitive::RingSize(_) | AtomPrimitive::MinRingSize(_) => {
                let sizes = self.ring_sizes(idx);
                if sizes.is_empty() {
                    "not in a ring".into()
                } else {
                    let list: Vec<String> = sizes.iter().map(ToString::to_string).collect();
                    format!("ring sizes {}", list.join(","))
                }
            }
            AtomPrimitive::RingCount(_) => format!("R{}", self.ring_sizes(idx).len()),
            AtomPrimitive::RingBondCount(_) => format!("x{}", self.ring_bond_count(idx)),
            AtomPrimitive::Isotope(_) => match atom.isotope {
                Some(m) if m != 0 => format!("isotope {m}"),
                _ => "no isotope label".into(),
            },
            AtomPrimitive::Chirality(_) => match atom.chirality {
                Chirality::CounterClockwise => "@".into(),
                Chirality::Clockwise => "@@".into(),
                Chirality::None => "no chirality".into(),
                _ => "non-tetrahedral stereo".into(),
            },
            AtomPrimitive::Valence(_) => format!("v{}", smarts_total_valence(self.mol, idx)),
            AtomPrimitive::Hybridization(_) => match self.hybridization(idx) {
                Some(h) => hybridization_name(h),
                None => "unknown hybridization".into(),
            },
            AtomPrimitive::HeteroNeighborCount(_) => {
                format!("z{}", hetero_neighbor_count(self.mol, idx, false))
            }
            AtomPrimitive::AliphaticHeteroNeighborCount(_) => {
                format!("Z{}", hetero_neighbor_count(self.mol, idx, true))
            }
            AtomPrimitive::Recursive(_) => "recursive pattern not rooted here".into(),
            AtomPrimitive::Wildcard => "any atom".into(),
        }
    }

    fn heavy_degree(&self, idx: AtomIdx) -> usize {
        self.mol
            .neighbors(idx)
            .filter(|(nb, _)| self.mol.atom(*nb).element.atomic_number() != 1)
            .count()
    }

    /// The term rewritten to the target atom's value, or `None` when the
    /// property has no single-value spelling (recursive SMARTS, no ring).
    pub(super) fn atom_replacement(&self, term: &AtomQuery, t: usize) -> Option<AtomQuery> {
        let idx = AtomIdx(t as u32);
        let atom = self.mol.atom(idx);
        let p = first_primitive(term)?;
        let prim = match p {
            AtomPrimitive::AtomicNum(_) => AtomPrimitive::AtomicNum(effective_atomic_number(atom)),
            AtomPrimitive::Symbol(_) => {
                if atom.wildcard {
                    return None;
                }
                AtomPrimitive::Symbol(atom.element.symbol().to_string())
            }
            AtomPrimitive::Aromatic(_) => AtomPrimitive::Aromatic(atom.aromatic),
            AtomPrimitive::Charge(_) => AtomPrimitive::Charge(atom.charge),
            AtomPrimitive::HCount(_) => AtomPrimitive::HCount(smarts_total_hcount(self.mol, idx)),
            AtomPrimitive::ImplicitHCount(_) => {
                AtomPrimitive::ImplicitHCount(implicit_hcount(self.mol, idx))
            }
            AtomPrimitive::Degree(_) => {
                AtomPrimitive::Degree(u8::try_from(self.mol.neighbors(idx).count()).ok()?)
            }
            AtomPrimitive::TotalConnectivity(_) => AtomPrimitive::TotalConnectivity(
                u8::try_from(self.mol.neighbors(idx).count()).ok()?
                    + implicit_hcount(self.mol, idx),
            ),
            AtomPrimitive::HeavyDegree(_) => {
                AtomPrimitive::HeavyDegree(u8::try_from(self.heavy_degree(idx)).ok()?)
            }
            AtomPrimitive::RingMembership(_) => AtomPrimitive::RingMembership(self.in_ring(idx)),
            AtomPrimitive::RingSize(_) => match self.ring_sizes(idx).first() {
                Some(&n) => AtomPrimitive::RingSize(u8::try_from(n).ok()?),
                None => AtomPrimitive::RingCount(0),
            },
            AtomPrimitive::MinRingSize(_) => match self.ring_sizes(idx).first() {
                Some(&n) => AtomPrimitive::MinRingSize(u8::try_from(n).ok()?),
                None => AtomPrimitive::RingCount(0),
            },
            AtomPrimitive::RingCount(_) => {
                AtomPrimitive::RingCount(u8::try_from(self.ring_sizes(idx).len()).ok()?)
            }
            AtomPrimitive::RingBondCount(_) => {
                AtomPrimitive::RingBondCount(u8::try_from(self.ring_bond_count(idx)).ok()?)
            }
            AtomPrimitive::Isotope(_) => AtomPrimitive::Isotope(atom.isotope.unwrap_or(0)),
            AtomPrimitive::Chirality(kind) => match atom.chirality {
                // Parity is relative to the mapped neighbours: offer the other sense.
                Chirality::CounterClockwise | Chirality::Clockwise => {
                    AtomPrimitive::Chirality(if *kind == 1 { 2 } else { 1 })
                }
                _ => return None,
            },
            AtomPrimitive::Valence(_) => {
                AtomPrimitive::Valence(smarts_total_valence(self.mol, idx))
            }
            AtomPrimitive::Hybridization(_) => {
                AtomPrimitive::Hybridization(self.hybridization(idx)?)
            }
            AtomPrimitive::HeteroNeighborCount(_) => AtomPrimitive::HeteroNeighborCount(
                u8::try_from(hetero_neighbor_count(self.mol, idx, false)).ok()?,
            ),
            AtomPrimitive::AliphaticHeteroNeighborCount(_) => {
                AtomPrimitive::AliphaticHeteroNeighborCount(
                    u8::try_from(hetero_neighbor_count(self.mol, idx, true)).ok()?,
                )
            }
            AtomPrimitive::Recursive(_) | AtomPrimitive::Wildcard => return None,
        };
        Some(AtomQuery::Primitive(prim))
    }

    pub(super) fn bond_value(&self, term: &BondQuery, b: usize) -> String {
        let entry = self.mol.bond(BondIdx(b as u32));
        match first_bond_primitive(term) {
            Some(BondPrimitive::Ring) => if self.is_ring_bond(b) {
                "ring bond"
            } else {
                "not a ring bond"
            }
            .into(),
            _ => bond_order_name(entry.order).into(),
        }
    }

    fn is_ring_bond(&self, b: usize) -> bool {
        let entry = self.mol.bond(BondIdx(b as u32));
        entry.order != BondOrder::Dative
            && self
                .rings()
                .rings()
                .iter()
                .any(|r| r.contains(&entry.atom1) && r.contains(&entry.atom2))
    }

    pub(super) fn bond_replacement(&self, term: &BondQuery, b: usize) -> Option<BondQuery> {
        let entry = self.mol.bond(BondIdx(b as u32));
        if matches!(first_bond_primitive(term), Some(BondPrimitive::Ring)) {
            let ring = BondQuery::Primitive(BondPrimitive::Ring);
            return Some(if self.is_ring_bond(b) {
                ring
            } else {
                BondQuery::Not(Box::new(ring))
            });
        }
        Some(BondQuery::Primitive(match entry.order {
            BondOrder::Single | BondOrder::Up | BondOrder::Down => BondPrimitive::Single,
            BondOrder::Double => BondPrimitive::Double,
            BondOrder::Triple => BondPrimitive::Triple,
            BondOrder::Quadruple => BondPrimitive::Quadruple,
            BondOrder::Aromatic => BondPrimitive::Aromatic,
            _ => BondPrimitive::Any,
        }))
    }
}

fn hybridization_name(h: u8) -> String {
    match h {
        1 => "sp".into(),
        2 => "sp2".into(),
        3 => "sp3".into(),
        4 => "sp3d".into(),
        5 => "sp3d2".into(),
        0 => "s".into(),
        other => format!("^{other}"),
    }
}

fn bond_order_name(order: BondOrder) -> &'static str {
    match order {
        BondOrder::Single | BondOrder::Up | BondOrder::Down => "single",
        BondOrder::Double => "double",
        BondOrder::Triple => "triple",
        BondOrder::Quadruple => "quadruple",
        BondOrder::Aromatic => "aromatic",
        BondOrder::Dative => "dative",
        BondOrder::Zero => "zero-order",
        _ => "query bond",
    }
}

fn element_name(p: &AtomPrimitive) -> String {
    match p {
        AtomPrimitive::Symbol(s) => s.clone(),
        AtomPrimitive::AtomicNum(n) => chematic_core::Element::from_atomic_number(*n)
            .map_or_else(|| format!("#{n}"), |e| e.symbol().to_string()),
        _ => String::new(),
    }
}

/// What an atom term requires, in words.
pub(super) fn describe_atom_term(term: &AtomQuery) -> String {
    match term {
        AtomQuery::Primitive(p) => describe_primitive(p),
        AtomQuery::Not(inner) => match inner.as_ref() {
            AtomQuery::Primitive(AtomPrimitive::RingMembership(true)) => "not in a ring".into(),
            other => format!("not ({})", describe_atom_term(other)),
        },
        AtomQuery::Or(..) | AtomQuery::And(..) => {
            let text = atom_query_to_smarts(term).unwrap_or_else(|_| "?".into());
            format!("one of [{text}]")
        }
    }
}

fn describe_primitive(p: &AtomPrimitive) -> String {
    match p {
        AtomPrimitive::AtomicNum(_) | AtomPrimitive::Symbol(_) => {
            format!("element {}", element_name(p))
        }
        AtomPrimitive::Aromatic(true) => "aromatic".into(),
        AtomPrimitive::Aromatic(false) => "aliphatic (non-aromatic)".into(),
        AtomPrimitive::Charge(c) => format!("formal charge {c:+}"),
        AtomPrimitive::HCount(h) => format!("{h} attached hydrogens (H{h})"),
        AtomPrimitive::ImplicitHCount(h) => format!("{h} implicit hydrogens (h{h})"),
        AtomPrimitive::Degree(d) => format!("{d} explicit connections (D{d})"),
        AtomPrimitive::TotalConnectivity(x) => format!("total connectivity {x} (X{x})"),
        AtomPrimitive::HeavyDegree(d) => format!("{d} non-hydrogen neighbours (d{d})"),
        AtomPrimitive::RingMembership(true) => "in a ring".into(),
        AtomPrimitive::RingMembership(false) => "not in a ring".into(),
        AtomPrimitive::RingSize(n) => format!("in a {n}-membered ring (k{n})"),
        AtomPrimitive::MinRingSize(n) => format!("smallest ring of size {n} (r{n})"),
        AtomPrimitive::RingCount(0) => "not in a ring (R0)".into(),
        AtomPrimitive::RingCount(n) => format!("in {n} SSSR rings (R{n})"),
        AtomPrimitive::RingBondCount(x) => format!("{x} ring bonds (x{x})"),
        AtomPrimitive::Isotope(0) => "no isotope label".into(),
        AtomPrimitive::Isotope(m) => format!("isotope {m}"),
        AtomPrimitive::Chirality(1) => "tetrahedral chirality @".into(),
        AtomPrimitive::Chirality(2) => "tetrahedral chirality @@".into(),
        AtomPrimitive::Chirality(_) => "chirality".into(),
        AtomPrimitive::Valence(v) => format!("total valence {v} (v{v})"),
        AtomPrimitive::Hybridization(h) => format!("{} hybridization", hybridization_name(*h)),
        AtomPrimitive::HeteroNeighborCount(n) => format!("{n} heteroatom neighbours (z{n})"),
        AtomPrimitive::AliphaticHeteroNeighborCount(n) => {
            format!("{n} aliphatic heteroatom neighbours (Z{n})")
        }
        AtomPrimitive::Recursive(q) => format!(
            "recursive pattern $({})",
            crate::smarts_writer::query_to_smarts(q).unwrap_or_else(|_| "?".into())
        ),
        AtomPrimitive::Wildcard => "any atom".into(),
    }
}

/// What a bond term requires, in words.
pub(super) fn describe_bond_term(term: &BondQuery) -> String {
    match term {
        BondQuery::Any => "single or aromatic bond (implicit)".into(),
        BondQuery::Primitive(p) => match p {
            BondPrimitive::Single => "single bond".into(),
            BondPrimitive::Double => "double bond".into(),
            BondPrimitive::Triple => "triple bond".into(),
            BondPrimitive::Quadruple => "quadruple bond".into(),
            BondPrimitive::Aromatic => "aromatic bond".into(),
            BondPrimitive::Any => "any bond".into(),
            BondPrimitive::Ring => "ring bond".into(),
            BondPrimitive::Up | BondPrimitive::Down => "directional single bond (/ or \\)".into(),
            BondPrimitive::DativeForward | BondPrimitive::DativeBackward => "dative bond".into(),
        },
        BondQuery::Not(inner) if **inner == BondQuery::Primitive(BondPrimitive::Ring) => {
            "not a ring bond".into()
        }
        _ => format!(
            "bond {}",
            bond_query_to_smarts(term).unwrap_or_else(|_| "?".into())
        ),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn names_and_descriptions_cover_every_value() {
        let hyb: Vec<String> = (0..=6).map(hybridization_name).collect();
        assert_eq!(hyb, ["s", "sp", "sp2", "sp3", "sp3d", "sp3d2", "^6"]);
        for (order, name) in [
            (BondOrder::Single, "single"),
            (BondOrder::Double, "double"),
            (BondOrder::Triple, "triple"),
            (BondOrder::Quadruple, "quadruple"),
            (BondOrder::Aromatic, "aromatic"),
            (BondOrder::Dative, "dative"),
            (BondOrder::Zero, "zero-order"),
            (BondOrder::QueryAny, "query bond"),
        ] {
            assert_eq!(bond_order_name(order), name);
        }
        assert_eq!(element_name(&AtomPrimitive::AtomicNum(6)), "C");
        assert_eq!(element_name(&AtomPrimitive::AtomicNum(250)), "#250");
        assert_eq!(element_name(&AtomPrimitive::Charge(1)), "");
        for p in [
            AtomPrimitive::ImplicitHCount(1),
            AtomPrimitive::HeavyDegree(2),
            AtomPrimitive::RingMembership(false),
            AtomPrimitive::RingCount(0),
            AtomPrimitive::RingCount(2),
            AtomPrimitive::Isotope(0),
            AtomPrimitive::Isotope(13),
            AtomPrimitive::Chirality(1),
            AtomPrimitive::Chirality(2),
            AtomPrimitive::Chirality(3),
            AtomPrimitive::Hybridization(4),
            AtomPrimitive::Wildcard,
        ] {
            assert!(!describe_primitive(&p).is_empty(), "{p:?}");
        }
        let not_ring = AtomQuery::Not(Box::new(AtomQuery::Primitive(
            AtomPrimitive::RingMembership(true),
        )));
        assert_eq!(describe_atom_term(&not_ring), "not in a ring");
        let not_charge = AtomQuery::Not(Box::new(AtomQuery::Primitive(AtomPrimitive::Charge(1))));
        assert!(describe_atom_term(&not_charge).starts_with("not ("));
        for p in [
            BondPrimitive::Quadruple,
            BondPrimitive::Any,
            BondPrimitive::Up,
            BondPrimitive::DativeForward,
        ] {
            assert!(!describe_bond_term(&BondQuery::Primitive(p)).is_empty());
        }
        let not_ring_bond = BondQuery::Not(Box::new(BondQuery::Primitive(BondPrimitive::Ring)));
        assert_eq!(describe_bond_term(&not_ring_bond), "not a ring bond");
        let or = BondQuery::Or(
            Box::new(BondQuery::Primitive(BondPrimitive::Single)),
            Box::new(BondQuery::Primitive(BondPrimitive::Double)),
        );
        assert_eq!(describe_bond_term(&or), "bond -,=");
        assert_eq!(
            first_primitive(&AtomQuery::Primitive(AtomPrimitive::Wildcard)),
            None
        );
        let and_bond = BondQuery::And(
            Box::new(BondQuery::Any),
            Box::new(BondQuery::Primitive(BondPrimitive::Ring)),
        );
        assert_eq!(first_bond_primitive(&and_bond), Some(&BondPrimitive::Ring));
    }

    #[test]
    fn target_values_for_dummy_and_stereo_atoms() {
        let mol = chematic_smiles::parse("*[C@H](F)Cl").unwrap();
        let facts = TargetFacts::new(&mol);
        let sym = AtomQuery::Primitive(AtomPrimitive::Symbol("C".into()));
        assert_eq!(facts.atom_value(&sym, 0), "* (dummy atom)");
        assert_eq!(facts.atom_replacement(&sym, 0), None);
        let wild = AtomQuery::Primitive(AtomPrimitive::Wildcard);
        assert_eq!(facts.atom_value(&wild, 1), "any atom");
        let chiral = AtomQuery::Primitive(AtomPrimitive::Chirality(1));
        assert_ne!(facts.atom_value(&chiral, 1), "no chirality");
        assert_eq!(facts.atom_value(&chiral, 2), "no chirality");
        assert_eq!(facts.atom_replacement(&chiral, 2), None);
        let hd = AtomQuery::Primitive(AtomPrimitive::HeavyDegree(1));
        assert_eq!(facts.atom_value(&hd, 1), "d3");
        let iso = AtomQuery::Primitive(AtomPrimitive::Isotope(13));
        assert_eq!(facts.atom_value(&iso, 1), "no isotope label");
    }
}
