//! The small editable graph a name is assembled into.

use super::{NameError, NameErrorKind};
use chematic_core::{Atom, AtomIdx, BondOrder, Element, Molecule, MoleculeBuilder};
use core::ops::Range;

/// Largest structure a name may describe (heavy atoms).
const MAX_ATOMS: usize = 500;

#[derive(Debug, Clone, Copy)]
pub(super) struct Node {
    element: u8,
    charge: i8,
    /// Sum of bond orders so far.
    used: u8,
}

#[derive(Debug, Clone, Default)]
pub(super) struct Graph {
    nodes: Vec<Node>,
    bonds: Vec<(usize, usize, u8)>,
}

impl Graph {
    pub(super) fn atom(
        &mut self,
        element: u8,
        charge: i8,
        span: &Range<usize>,
    ) -> Result<usize, NameError> {
        if self.nodes.len() >= MAX_ATOMS {
            return Err(too_large(span));
        }
        self.nodes.push(Node {
            element,
            charge,
            used: 0,
        });
        Ok(self.nodes.len() - 1)
    }

    /// Hydrogens (or free valences) left on an atom.
    pub(super) fn free(&self, atom: usize) -> u8 {
        let node = self.nodes[atom];
        let valence: u8 = match (node.element, node.charge) {
            (6, 0) => 4,
            (7, 0) => 3,
            (7, 1) => 4,
            (8, 0) | (16, 0) => 2,
            _ => 1,
        };
        valence.saturating_sub(node.used)
    }

    pub(super) fn bond_order(&self, a: usize, b: usize) -> u8 {
        self.bonds
            .iter()
            .find(|(x, y, _)| (*x, *y) == (a, b) || (*x, *y) == (b, a))
            .map_or(0, |bond| bond.2)
    }

    /// Add a bond of `order`, or raise the order of the existing one.
    pub(super) fn bond(
        &mut self,
        a: usize,
        b: usize,
        order: u8,
        span: &Range<usize>,
    ) -> Result<(), NameError> {
        if self.free(a) < order || self.free(b) < order {
            return Err(NameError {
                kind: NameErrorKind::Valence,
                span: span.clone(),
            });
        }
        self.nodes[a].used += order;
        self.nodes[b].used += order;
        match self
            .bonds
            .iter_mut()
            .find(|(x, y, _)| (*x, *y) == (a, b) || (*x, *y) == (b, a))
        {
            Some(bond) => bond.2 += order,
            None => self.bonds.push((a, b, order)),
        }
        Ok(())
    }

    /// Copy `other` in and return the new index of its atom `attach`.
    pub(super) fn merge(
        &mut self,
        other: &Graph,
        attach: usize,
        span: &Range<usize>,
    ) -> Result<usize, NameError> {
        let base = self.nodes.len();
        if base + other.nodes.len() > MAX_ATOMS {
            return Err(too_large(span));
        }
        self.nodes.extend_from_slice(&other.nodes);
        self.bonds
            .extend(other.bonds.iter().map(|&(a, b, o)| (a + base, b + base, o)));
        Ok(base + attach)
    }

    pub(super) fn molecule(&self, span: &Range<usize>) -> Result<Molecule, NameError> {
        let refuse = || NameError {
            kind: NameErrorKind::Unsupported,
            span: span.clone(),
        };
        let mut builder = MoleculeBuilder::with_capacity(self.nodes.len(), self.bonds.len());
        for node in &self.nodes {
            let element = Element::from_atomic_number(node.element).ok_or_else(refuse)?;
            let mut atom = Atom::new(element);
            if node.charge != 0 {
                atom.charge = node.charge;
                atom.hydrogen_count = Some(0);
            }
            builder.add_atom(atom);
        }
        for &(a, b, order) in &self.bonds {
            let order = match order {
                1 => BondOrder::Single,
                2 => BondOrder::Double,
                _ => BondOrder::Triple,
            };
            builder
                .add_bond(AtomIdx(a as u32), AtomIdx(b as u32), order)
                .map_err(|_| refuse())?;
        }
        Ok(builder.build())
    }
}

fn too_large(span: &Range<usize>) -> NameError {
    NameError {
        kind: NameErrorKind::TooLarge,
        span: span.clone(),
    }
}
