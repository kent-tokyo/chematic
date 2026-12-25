//! MRV's `mrvValence` and `hydrogenCount` atom attributes.

use chematic_core::{AtomIdx, BondOrder, Molecule};

use super::MrvAtom;

/// The bond order sum `mrvValence` counts, or `None` with an aromatic bond,
/// where it is not defined.
fn bond_sum(mol: &Molecule, idx: AtomIdx) -> Option<u8> {
    mol.neighbors(idx).try_fold(0u8, |sum, (_, bond)| {
        let bond = mol.bond(bond);
        match bond.order {
            BondOrder::Aromatic => None,
            BondOrder::Dative if bond.atom1 == idx => Some(sum),
            order => Some(sum.saturating_add(order.order_int())),
        }
    })
}

/// `mrvValence` for an atom whose hydrogen count the bonds do not give.
pub(super) fn attribute(mol: &Molecule, idx: AtomIdx) -> Option<String> {
    let atom = mol.atom(idx);
    let h = atom.hydrogen_count.filter(|_| !atom.wildcard)?;
    if h == chematic_core::valence::valence_inferred_hcount(mol, idx)
        && crate::mol2000::rdkit_anion_hcount(mol, idx, atom).is_none_or(|r| r == h)
    {
        return None;
    }
    let valence = bond_sum(mol, idx)?.saturating_add(h);
    Some(format!("mrvValence=\"{valence}\""))
}

/// Set the hydrogens the source states. `indices` are the built atoms, in
/// the order of `atoms`.
pub(super) fn apply(mol: &mut Molecule, atoms: &[MrvAtom], indices: &[AtomIdx]) {
    for (atom, &idx) in atoms.iter().zip(indices) {
        let hydrogens = atom.hydrogen_count.or_else(|| {
            atom.valence
                .and_then(|v| bond_sum(mol, idx).map(|sum| v.saturating_sub(sum)))
        });
        if let Some(h) = hydrogens {
            mol.set_hydrogen_count(idx, Some(h));
        }
    }
}
