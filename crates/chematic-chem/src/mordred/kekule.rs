//! Bond orders of the Kekulé structure RDKit's `Kekulize` gives.

use chematic_core::{BondIdx, BondOrder, Molecule};

/// One order per bond of `mol`; `None` when it cannot be kekulized.
pub(super) fn orders(mol: &Molecule) -> Option<Vec<BondOrder>> {
    // Stereo bond markers are single bonds here.
    let mut orders: Vec<BondOrder> = mol
        .bonds()
        .map(|(_, b)| match b.order {
            BondOrder::Up | BondOrder::Down => BondOrder::Single,
            order => order,
        })
        .collect();
    if !orders.contains(&BondOrder::Aromatic) {
        return Some(orders);
    }
    let valid = chematic_core::kekulize(mol).ok()?;
    let kekule = chematic_perception::rdkit_canonical_kekule(mol, &valid).unwrap_or(valid);
    let applied = chematic_core::apply_kekule(mol, &kekule);
    for (i, order) in orders.iter_mut().enumerate() {
        if *order == BondOrder::Aromatic {
            *order = applied.bond(BondIdx(i as u32)).order;
        }
    }
    (!orders.contains(&BondOrder::Aromatic)).then_some(orders)
}
