use chematic_core::{AtomIdx, BondIdx, Molecule};

/// Consume a coordinate-bond field or its comma-separated continuation.
pub(super) fn parse_field(field: &str, active: &mut Option<char>, mol: &mut Molecule) -> bool {
    if let Some(rest) = field.strip_prefix("C:") {
        apply_dative_pair(rest, mol);
        *active = Some('C');
        true
    } else if *active == Some('C') && super::is_atom_bond_pair(field) {
        apply_dative_pair(field, mol);
        true
    } else {
        false
    }
}

/// Apply a valid CX coordinate-bond pair, preserving its donor direction.
pub(super) fn apply_dative_pair(pair: &str, mol: &mut Molecule) {
    let Some((atom, bond)) = pair.split_once('.') else {
        return;
    };
    let (Ok(atom), Ok(bond)) = (atom.parse::<u32>(), bond.parse::<u32>()) else {
        return;
    };
    let (atom, bond) = (AtomIdx(atom), BondIdx(bond));
    if bond.0 as usize >= mol.bond_count() {
        return;
    }
    let entry = mol.bond(bond);
    if entry.atom1 == atom || entry.atom2 == atom {
        mol.set_dative_bond(bond, atom);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::parse_cxsmiles;

    #[test]
    fn coordinate_donor_can_be_either_bond_endpoint() {
        for (input, donor) in [("N[Cu+2] |C:0.0|", 0), ("N[Cu+2] |C:1.0|", 1)] {
            let cx = parse_cxsmiles(input).unwrap();
            let bond = cx.mol.bond(BondIdx(0));
            assert_eq!(bond.order, chematic_core::BondOrder::Dative);
            assert_eq!(bond.atom1, AtomIdx(donor));
        }
    }
}
