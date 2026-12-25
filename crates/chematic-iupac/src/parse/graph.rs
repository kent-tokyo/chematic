//! The small editable graph a name is assembled into.

use super::{NameError, NameErrorKind};
use chematic_core::{Atom, AtomIdx, BondOrder, Element, Molecule, MoleculeBuilder};
use core::ops::Range;

/// Largest structure a name may describe (heavy atoms).
const MAX_ATOMS: usize = 500;
/// Bond order marker for a benzene ring bond.
const AROMATIC: u8 = 4;

#[derive(Debug, Clone, Copy)]
pub(super) struct Node {
    element: u8,
    charge: i8,
    aromatic: bool,
    /// Hydrogens that the bonds alone do not imply (`[nH]`).
    hydrogens: Option<u8>,
    valence: u8,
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
        let valence = match (element, charge) {
            (6, 0) | (7, 1) => 4,
            (7, 0) => 3,
            (8, 0) | (16, 0) => 2,
            (5, 0) | (15, 0) => 3,
            (14, 0) => 4,
            _ => 1,
        };
        self.nodes.push(Node {
            element,
            charge,
            aromatic: false,
            hydrogens: None,
            valence,
            used: 0,
        });
        Ok(self.nodes.len() - 1)
    }

    /// Hydrogens (or free valences) left on an atom.
    pub(super) fn free(&self, atom: usize) -> u8 {
        let node = self.nodes[atom];
        node.valence.saturating_sub(node.used)
    }

    /// A sulfur in a higher oxidation state (sulfoxide 4, sulfone 6).
    pub(super) fn set_valence(&mut self, atom: usize, valence: u8) {
        self.nodes[atom].valence = valence;
    }

    pub(super) fn has_double(&self, atom: usize) -> bool {
        self.bonds
            .iter()
            .any(|&(a, b, order)| order == 2 && (a == atom || b == atom))
    }

    /// Turn an existing ring bond into an aromatic one.
    pub(super) fn make_aromatic(&mut self, a: usize, b: usize) {
        self.nodes[a].aromatic = true;
        self.nodes[b].aromatic = true;
        for bond in &mut self.bonds {
            if (bond.0, bond.1) == (a, b) || (bond.0, bond.1) == (b, a) {
                bond.2 = AROMATIC;
            }
        }
    }

    /// Hydrogens written on an atom (`[nH]`).
    pub(super) fn set_hydrogens(&mut self, atom: usize, hydrogens: u8) {
        self.nodes[atom].hydrogens = Some(hydrogens);
    }

    /// Make the six carbons a benzene ring.
    pub(super) fn benzene(&mut self, atoms: &[usize; 6]) {
        for (i, &a) in atoms.iter().enumerate() {
            let node = &mut self.nodes[a];
            node.aromatic = true;
            node.used += 3;
            self.bonds.push((a, atoms[(i + 1) % 6], AROMATIC));
        }
    }

    /// The anionic oxygens, in the order they were added.
    pub(super) fn anions(&self) -> Vec<usize> {
        (0..self.nodes.len())
            .filter(|&i| self.nodes[i].element == 8 && self.nodes[i].charge == -1)
            .collect()
    }

    /// Turn an anionic oxygen into one that takes a second bond.
    pub(super) fn neutralize(&mut self, atom: usize) {
        let node = &mut self.nodes[atom];
        node.charge = 0;
        node.valence = 2;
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
        let mut builder = MoleculeBuilder::with_capacity(self.nodes.len(), self.bonds.len());
        for (index, node) in self.nodes.iter().enumerate() {
            let element =
                Element::from_atomic_number(node.element).ok_or_else(|| too_large(span))?;
            let mut atom = Atom::new(element);
            atom.aromatic = node.aromatic;
            atom.hydrogen_count = node.hydrogens;
            // Silicon is written in brackets, so it says its hydrogens.
            if node.element == 14 {
                atom.hydrogen_count = Some(self.free(index));
            }
            if node.charge != 0 {
                atom.charge = node.charge;
                // Ammonium keeps its hydrogens; other ions here have none.
                let h = if node.element == 7 {
                    self.free(index)
                } else {
                    0
                };
                atom.hydrogen_count = Some(node.hydrogens.unwrap_or(h));
            }
            builder.add_atom(atom);
        }
        for &(a, b, order) in &self.bonds {
            let order = match order {
                1 => BondOrder::Single,
                2 => BondOrder::Double,
                AROMATIC => BondOrder::Aromatic,
                _ => BondOrder::Triple,
            };
            builder
                .add_bond(AtomIdx(a as u32), AtomIdx(b as u32), order)
                .map_err(|_| too_large(span))?;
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
