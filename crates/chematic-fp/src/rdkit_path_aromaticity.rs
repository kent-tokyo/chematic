//! Aromaticity projection shared by RDKit path fingerprints.
use chematic_core::{AtomIdx, BondIdx, BondOrder, Molecule};
use chematic_perception::aromaticity::AromaticityModel;

#[inline]
pub(crate) fn is_atom_aromatic(
    mol: &Molecule,
    aromaticity: Option<&AromaticityModel>,
    idx: AtomIdx,
) -> bool {
    if mol.atom(idx).aromatic {
        return true;
    }
    match aromaticity {
        Some(model) => model.is_atom_aromatic(idx),
        None => false,
    }
}

#[inline]
pub(crate) fn is_bond_aromatic(
    mol: &Molecule,
    aromaticity: Option<&AromaticityModel>,
    bidx: BondIdx,
) -> bool {
    let bond = mol.bond(bidx);
    bond.order == BondOrder::Aromatic
        || matches!(aromaticity, Some(model) if model.is_bond_aromatic(bidx))
}
