use chematic_core::{AtomIdx, BondOrder, Element, Molecule};

/// Atoms with neither `VAL=` nor `HCOUNT=` take the CTfile default valence,
/// as in the V2000 reader: Se, As, Si, Ge, Sn and other elements outside the SMILES
/// organic subset, so their implicit hydrogens must be materialized here
/// (selenophenol `[SeH]c1ccccc1` must not lose its H on a V3000 round trip).
pub(super) fn apply_v3000_default_valences(mol: &mut Molecule) {
    for index in 0..mol.atom_count() {
        let atom = AtomIdx(index as u32);
        let identity = mol.atom(atom);
        if identity.charge != 0 || identity.hydrogen_count.is_some() {
            continue;
        }
        if mol
            .neighbors(atom)
            .any(|(_, bond)| mol.bond(bond).order == BondOrder::Aromatic)
        {
            continue;
        }
        let bonds = chematic_core::valence::bond_order_sum(mol, atom);
        if let Some(valence) =
            crate::mol2000::reader::ctfile_default_valence(mol.atom(atom).element, bonds)
        {
            mol.set_hydrogen_count(atom, Some(valence - bonds));
        }
    }
}

/// Fix the hydrogens of a neutral C, N or O atom that carries
/// `radical_deficit` unpaired electrons (CTfile RAD 2 = 1, RAD 3 = 2), unless
/// its hydrogen count is already fixed. Shared by the V2000 `M  RAD` reader.
pub(crate) fn apply_radical_hydrogens(mol: &mut Molecule, atom: AtomIdx, radical_deficit: u8) {
    let identity = mol.atom(atom);
    if identity.charge != 0
        || identity.hydrogen_count.is_some()
        || !matches!(identity.element, Element::C | Element::N | Element::O)
    {
        return;
    }
    let Some(&normal_valence) = identity.element.normal_valences().first() else {
        return;
    };
    let aromatic_bonds = mol
        .neighbors(atom)
        .filter(|&(_, bond)| mol.bond(bond).order == BondOrder::Aromatic)
        .count() as u8;
    let drawn = super::v3000_valence_bond_order_sum(mol, atom).saturating_add(aromatic_bonds / 2);
    mol.set_hydrogen_count(
        atom,
        Some(normal_valence.saturating_sub(drawn.saturating_add(radical_deficit))),
    );
}

/// Unpaired electrons that a stored hydrogen count implies on a neutral C, N
/// or O atom: the inverse of [`apply_radical_hydrogens`], for writers whose
/// format states radicals rather than hydrogen counts.
pub(crate) fn radical_electrons(mol: &Molecule, atom: AtomIdx) -> u8 {
    let identity = mol.atom(atom);
    let Some(hydrogens) = identity.hydrogen_count else {
        return 0;
    };
    if identity.wildcard
        || identity.charge != 0
        || !matches!(identity.element, Element::C | Element::N | Element::O)
    {
        return 0;
    }
    let Some(&normal_valence) = identity.element.normal_valences().first() else {
        return 0;
    };
    let aromatic_bonds = mol
        .neighbors(atom)
        .filter(|&(_, bond)| mol.bond(bond).order == BondOrder::Aromatic)
        .count() as u8;
    let drawn = super::v3000_valence_bond_order_sum(mol, atom).saturating_add(aromatic_bonds / 2);
    normal_valence.saturating_sub(drawn.saturating_add(hydrogens))
}
