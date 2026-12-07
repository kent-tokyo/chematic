//! The `/`/`\\` marker that declares a double bond's E/Z.

use chematic_core::{AtomIdx, BondOrder, Molecule};

/// The substituent of `end` (double-bonded to `other`) that carries a
/// `/`/`\\` marker in `mol`, and whether the marker puts it above `end`.
/// A stored direction (read from its anchor, atom1 when none) wins over a
/// literal `Up`/`Down` order (read from atom1), as in the SMILES writer.
pub(crate) fn marked_substituent(
    mol: &Molecule,
    end: AtomIdx,
    other: AtomIdx,
) -> Option<(AtomIdx, bool)> {
    // A drawing read from a file can hold a wedge (`Up`/`Down` order) of a
    // neighbouring stereocentre on one substituent bond and the E/Z
    // direction on another: look at stored directions on every substituent
    // first.
    let marker = |literal: bool| {
        mol.neighbors(end).find_map(|(sub, bi)| {
            if sub == other {
                return None;
            }
            let bond = mol.bond(bi);
            let (dir, anchor) = match (mol.bond_direction(bi), bond.order) {
                (Some(dir), _) => (dir, mol.bond_direction_anchor(bi).unwrap_or(bond.atom1)),
                (None, BondOrder::Up | BondOrder::Down) if literal => (bond.order, bond.atom1),
                _ => return None,
            };
            // `Up` read from `anchor`: the far atom is above the anchor.
            let far_above = dir == BondOrder::Up;
            Some((sub, if anchor == end { far_above } else { !far_above }))
        })
    };
    marker(false).or_else(|| marker(true))
}
