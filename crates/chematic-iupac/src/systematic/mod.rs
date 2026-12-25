//! Substitutive names for molecules the other namers refuse: ring parents and
//! carbon chains with prefixes and one kind of suffix (issue #2484).
//!
//! Names are proposed freely and then **read back** with [`parse_name`]: one is
//! returned only when it reads to the same atoms and bonds as the input, so a
//! wrong numbering or an unsupported spelling gives no name, never a wrong
//! one. Stereochemistry is not part of the comparison; it is added by the
//! caller, as for every other namer.

use crate::parse_name;
use chematic_core::{AtomIdx, BondOrder, Chirality, Molecule};

mod parents;
mod rings;
mod substituents;

/// Largest molecule worth naming, in atoms.
const MAX_ATOMS: usize = 80;
/// Most proposals read back for one molecule.
const MAX_ATTEMPTS: usize = 400;

/// The constitution of `mol` as canonical SMILES.
fn constitution(mol: &Molecule) -> String {
    let mut plain = mol.clone();
    for i in 0..plain.atom_count() {
        plain.set_chirality(AtomIdx(i as u32), Chirality::None);
    }
    let drawn: Vec<_> = plain
        .bonds()
        .filter(|(_, b)| matches!(b.order, BondOrder::Up | BondOrder::Down))
        .map(|(i, _)| i)
        .collect();
    for bond in drawn {
        plain.set_bond_order(bond, BondOrder::Single);
    }
    chematic_smiles::canonical_smiles(&chematic_perception::apply_aromaticity(&plain))
}

/// The first proposal that reads back as `mol`.
pub(crate) fn name(mol: &Molecule) -> Option<String> {
    let graph = substituents::Graph::new(mol)?;
    let target = constitution(mol);
    parents::proposals(&graph)
        .take(MAX_ATTEMPTS)
        .find(|proposal| {
            parse_name(proposal).is_ok_and(|read| {
                read.atom_count() == mol.atom_count() && constitution(&read) == target
            })
        })
}
