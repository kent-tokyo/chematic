//! `M  RAD` for aromatic radicals written with Kekulé bonds, where the atom
//! line's valence field cannot be used.
use chematic_core::{BondOrder, Element, Molecule};
use std::fmt::Write as _;

pub(super) fn write_aromatic_radicals(out: &mut String, mol: &Molecule) {
    let candidates: Vec<_> = mol
        .atoms()
        .filter_map(|(idx, atom)| {
            let h = atom.hydrogen_count?;
            if atom.wildcard
                || atom.charge != 0
                || !matches!(atom.element, Element::C | Element::N | Element::O)
                || !mol
                    .neighbors(idx)
                    .any(|(_, b)| mol.bond(b).order == BondOrder::Aromatic)
            {
                return None;
            }
            let normal = *atom.element.normal_valences().first()?;
            // Cheap test before kekulizing: room left beside the sigma bonds.
            let sigma = mol.neighbors(idx).count() as u8;
            (sigma.saturating_add(h) < normal).then_some((idx, normal, h))
        })
        .collect();
    if candidates.is_empty() {
        return;
    }
    let Some(orders) = crate::mol2000::kekule_orders_for_writing(mol) else {
        return;
    };
    let entries: Vec<(u32, u8)> = candidates
        .into_iter()
        .filter_map(|(idx, normal, h)| {
            let drawn = mol.neighbors(idx).fold(0u8, |sum, (_, b)| {
                let order = orders.get(&b).copied().unwrap_or(mol.bond(b).order);
                sum.saturating_add(order.order_int())
            });
            // `M  RAD` codes: 2 doublet, 3 triplet.
            match normal.saturating_sub(drawn.saturating_add(h)) {
                1 => Some((idx.0 + 1, 2)),
                2 => Some((idx.0 + 1, 3)),
                _ => None,
            }
        })
        .collect();
    for chunk in entries.chunks(8) {
        write!(out, "M  RAD{:>3}", chunk.len()).expect("writing to String cannot fail");
        for &(idx, code) in chunk {
            write!(out, "{idx:>4}{code:>4}").expect("writing to String cannot fail");
        }
        out.push('\n');
    }
}
