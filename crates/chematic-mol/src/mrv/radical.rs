//! MRV's `radical` atom attribute.

use chematic_core::{AtomIdx, Molecule};

use super::MrvAtom;

/// The attribute for an atom whose hydrogen count leaves unpaired electrons.
pub(super) fn attribute(mol: &Molecule, idx: AtomIdx) -> Option<&'static str> {
    match crate::mol3000::radical_electrons(mol, idx) {
        1 => Some("radical=\"monovalent\""),
        2 => Some("radical=\"divalent\""),
        3 => Some("radical=\"trivalent\""),
        _ => None,
    }
}

/// Fix the hydrogens of the atoms the source marks as radicals. `indices`
/// are the built atoms, in the order of `atoms`.
pub(super) fn apply(mol: &mut Molecule, atoms: &[MrvAtom], indices: &[AtomIdx]) {
    for (atom, &idx) in atoms.iter().zip(indices) {
        if atom.radical_electrons > 0 {
            crate::mol3000::apply_radical_hydrogens(mol, idx, atom.radical_electrons);
        }
    }
}
