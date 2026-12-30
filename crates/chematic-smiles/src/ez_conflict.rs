//! Contradictory `/` and `\` marks at one end of a double bond.
use chematic_core::{AtomIdx, BondOrder, Molecule};

use crate::canonical::morgan_ranks;
use crate::error::SmilesError;
use crate::writer::{in_ring_smaller_than_eight, raw_bond_direction};

/// Reject a molecule whose marks put both substituents of one double-bond end
/// on the same side, as in `C/C(\F)=C/F`.
///
/// Only double bonds that can have E/Z and are marked at both ends count, and
/// one of the two marks must serve this double bond alone. When both lead to
/// another double bond, they state the E/Z of those: this is how RDKit and
/// chematic write `N/C(O)=C\C(=C/C=C(/F)C)/C=C(\O)N`, whose middle double bond
/// is unspecified.
pub(crate) fn reject_conflicting_marks(mol: &Molecule) -> Result<(), SmilesError> {
    let mut ranks = None;
    for (index, bond) in mol.bonds() {
        if bond.order != BondOrder::Double {
            continue;
        }
        let ends = [(bond.atom1, bond.atom2), (bond.atom2, bond.atom1)];
        let marks = ends.map(|(end, far)| marks_at(mol, end, far));
        let Some(conflict) = marks.iter().position(|marks| {
            matches!(marks[..], [(first, own), (second, own_too)]
                    if first == second && (own || own_too))
        }) else {
            continue;
        };
        if marks[1 - conflict].is_empty() || in_ring_smaller_than_eight(mol, index) {
            continue;
        }
        let ranks = ranks.get_or_insert_with(|| morgan_ranks(mol));
        let stereogenic = ends.iter().all(|&(end, far)| {
            let mut sides = mol
                .neighbors(end)
                .filter(|&(neighbor, _)| neighbor != far)
                .map(|(neighbor, _)| ranks[neighbor.0 as usize]);
            sides.next() != sides.next()
        });
        if stereogenic {
            return Err(SmilesError::ConflictingBondDirections {
                atom: ends[conflict].0.0 as usize,
            });
        }
    }
    Ok(())
}

/// For each marked bond at `end` other than the one to `far`: whether its
/// substituent lies above the double bond, and whether the mark serves no
/// other double bond.
fn marks_at(mol: &Molecule, end: AtomIdx, far: AtomIdx) -> Vec<(bool, bool)> {
    mol.neighbors(end)
        .filter(|&(neighbor, _)| neighbor != far)
        .filter_map(|(neighbor, bond)| {
            let direction = raw_bond_direction(mol, bond)?;
            let anchor = mol
                .bond_direction_anchor(bond)
                .unwrap_or(mol.bond(bond).atom1);
            let own = !mol
                .neighbors(neighbor)
                .any(|(_, other)| mol.bond(other).order == BondOrder::Double);
            Some(((direction == BondOrder::Up) == (anchor == end), own))
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use crate::{SmilesError, parse};

    #[test]
    fn contradictory_marks_are_an_error() {
        for (smiles, atom) in [
            (r"C/C(\F)=C/F", 1),
            (r"C/C(\F)=C\F", 1),
            (r"F/C=C(/F)/C", 2),
            (r"C/C=C(/F)/C1CC1", 2),
            // One of the marks belongs to the middle double bond only.
            (r"C/C(=C/F)\C=C/F", 1),
            // Aromatic bonds and ring closures carry marks too.
            (r"N(/c3ccc(Br)cc3)=c/1/n2ccccc2cc(n1)C(=O)OCC", 8),
        ] {
            assert_eq!(
                parse(smiles).err().unwrap(),
                SmilesError::ConflictingBondDirections { atom },
                "{smiles}"
            );
        }
    }

    #[test]
    fn consistent_or_unrelated_marks_are_read() {
        for smiles in [
            r"C/C(F)=C/F",
            r"C/C(/F)=C/F",
            r"C\C(\F)=C/F",
            r"F/C=C(\F)/C",
            // Both marks belong to the outer double bonds.
            r"C=C(C)/C(F)=C\C=C(/C=C(\O)C1CC1)/C=C(\N)O",
            // The middle double bond has no E/Z.
            r"F/C=C/C(/C=C/F)=C",
            r"F/C=C/C(\C=C/F)=C/C=C/F",
            r"C/C(=C/F)/C=C/F",
            // No mark at the other end, so no E/Z is stated.
            r"C/C(\F)=CF",
            r"C/C(\F)C=C",
        ] {
            assert!(parse(smiles).is_ok(), "{smiles}");
        }
    }
}
