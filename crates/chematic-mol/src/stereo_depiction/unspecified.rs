//! Exact unspecified E/Z eligibility with bounded substituent storage.

use super::{AtomIdx, BondIdx, BondOrder, HashMap, Molecule, in_ring_smaller_than};

/// Whether both ends of the double bond `bond` carry a `/`/`\\` marker, so
/// its E/Z is declared even when no CIP label could be given (a double bond
/// made stereogenic only by a stereocentre across a ring,
/// `C/C=C1\\CC[C@H](C)CC1`).
pub(super) fn declared_by_markers(mol: &Molecule, bond: BondIdx) -> bool {
    let b = mol.bond(bond);
    super::marked_substituent(mol, b.atom1, b.atom2).is_some()
        && super::marked_substituent(mol, b.atom2, b.atom1).is_some()
}

/// Whether the branch of `end` through `s0` (which takes in the other
/// substituent too when the two close a ring through `end`) holds another
/// stereo element: a stereocentre, or a double bond outside small rings
/// with a substituent on each end. Such an element can
/// tell two otherwise equal substituents apart: the E/Z of
/// `CC=C1CC[C@H](C)CC1`, of two exocyclic double bonds on one ring, or of
/// `C/C=C\\CC(C/C=C/C)=CC` whose two allyl branches differ only in E/Z.
fn branches_told_apart(mol: &Molecule, end: AtomIdx, s0: AtomIdx, db: BondIdx) -> bool {
    let mut seen = vec![false; mol.atom_count()];
    seen[end.0 as usize] = true;
    seen[s0.0 as usize] = true;
    let mut stack = vec![s0];
    let mut stereo = false;
    while let Some(a) = stack.pop() {
        if mol.atom(a).chirality.is_tetrahedral() {
            stereo = true;
        }
        for (nb, bi) in mol.neighbors(a) {
            let bond = mol.bond(bi);
            if bi != db
                && bond.order == BondOrder::Double
                && !(mol.atom(bond.atom1).aromatic && mol.atom(bond.atom2).aromatic)
                && !in_ring_smaller_than(mol, bi, 8)
                && end_subs(mol, bond.atom1, bond.atom2, bi).is_some()
                && end_subs(mol, bond.atom2, bond.atom1, bi).is_some()
            {
                stereo = true;
            }
            if !seen[nb.0 as usize] {
                seen[nb.0 as usize] = true;
                stack.push(nb);
            }
        }
    }
    stereo
}

/// Store only the two substituents that a qualifying end can have, while
/// counting all neighbors exactly as the original unbounded Vec did.
fn end_subs(
    mol: &Molecule,
    end: AtomIdx,
    other: AtomIdx,
    db: BondIdx,
) -> Option<([AtomIdx; 2], usize)> {
    let mut subs = [AtomIdx(0); 2];
    let mut len = 0;
    for (nb, bi) in mol.neighbors(end) {
        if nb != other && mol.bond(bi).order != BondOrder::Dative {
            if len < subs.len() {
                subs[len] = nb;
            }
            len += 1;
        }
    }
    let cumulated = mol
        .neighbors(end)
        .any(|(_, bi)| bi != db && mol.bond(bi).order == BondOrder::Double);
    let h = chematic_core::implicit_hcount(mol, end) as usize;
    (!cumulated && len != 0 && len + h <= 2).then_some((subs, len))
}

/// Double bonds outside small rings whose ends each have one or two
/// distinct substituents (an implicit H or a lone pair making up the
/// rest), with no E/Z in `declared`.
pub(super) fn unspecified_double_bonds(
    mol: &Molecule,
    declared: &HashMap<BondIdx, chematic_core::atom::CipCode>,
) -> Vec<BondIdx> {
    let classes = std::cell::OnceCell::new();
    let distinct = |end: AtomIdx, db: BondIdx, subs: &[AtomIdx]| {
        // Atom-map numbers tell otherwise equal substituents apart, as
        // they do for readers that perceive stereo from a mapped drawing.
        // Stereocentres (for example the two mirror-image bridgeheads on an
        // iminium nitrogen) tell otherwise equal substituents apart too:
        // RDKit's ranking uses their configurations.
        subs.len() < 2
            || mol.atom(subs[0]).atom_map != mol.atom(subs[1]).atom_map
            || subs.iter().any(|&s| mol.atom(s).chirality.is_tetrahedral())
            || branches_told_apart(mol, end, subs[0], db)
            || {
                let classes =
                    classes.get_or_init(|| chematic_smiles::topological_equivalence_classes(mol));
                classes[subs[0].0 as usize] != classes[subs[1].0 as usize]
            }
    };
    let mut out: Vec<BondIdx> = mol
        .bonds()
        .filter(|&(bi, b)| {
            if b.order != BondOrder::Double
                || declared.contains_key(&bi)
                || declared_by_markers(mol, bi)
                || (mol.atom(b.atom1).aromatic && mol.atom(b.atom2).aromatic)
            {
                return false;
            }
            let (Some((s1, n1)), Some((s2, n2))) = (
                end_subs(mol, b.atom1, b.atom2, bi),
                end_subs(mol, b.atom2, b.atom1, bi),
            ) else {
                return false;
            };
            !in_ring_smaller_than(mol, bi, 8)
                && distinct(b.atom1, bi, &s1[..n1])
                && distinct(b.atom2, bi, &s2[..n2])
        })
        .map(|(bi, _)| bi)
        .collect();
    out.sort_by_key(|b| b.0);
    out
}

/// Whether `bond` (in `unspecified_double_bonds`) has an end whose two
/// substituents are topologically equal and told apart only by stereo
/// elements in their branches. Its E/Z is invisible to graph-based
/// perception, so a drawing read from a file is the only record of it.
pub(super) fn told_apart_only_by_branch_stereo(mol: &Molecule, bond: BondIdx) -> bool {
    let b = mol.bond(bond);
    let classes = chematic_smiles::topological_equivalence_classes(mol);
    [(b.atom1, b.atom2), (b.atom2, b.atom1)]
        .into_iter()
        .any(|(end, other)| {
            let Some((subs, 2)) = end_subs(mol, end, other, bond) else {
                return false;
            };
            mol.atom(subs[0]).atom_map == mol.atom(subs[1]).atom_map
                && !subs.iter().any(|&s| mol.atom(s).chirality.is_tetrahedral())
                && classes[subs[0].0 as usize] == classes[subs[1].0 as usize]
        })
}

#[cfg(test)]
#[path = "unspecified_reference_tests.rs"]
mod reference_tests;
