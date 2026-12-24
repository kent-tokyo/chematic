//! Bounded, fail-closed recovery of ring- and alkene-coupled 3D stereo.
use super::*;

// Two identical terminal methyls or halogens cannot be distinguished by
// stereo elsewhere in the molecule. Keep isotopically different ligands.
fn duplicate_terminal_ligands(mol: &Molecule, center: AtomIdx) -> bool {
    let terminals: Vec<_> = mol
        .neighbors(center)
        .filter_map(|(idx, bond)| {
            let atom = mol.atom(idx);
            if mol.degree(idx) != 1
                || atom.wildcard
                || atom.aromatic
                || atom.charge != 0
                || mol.bond(bond).order != BondOrder::Single
                || !matches!(
                    atom.element,
                    Element::C | Element::F | Element::CL | Element::BR | Element::I
                )
            {
                return None;
            }
            let hydrogens = chematic_core::implicit_hcount(mol, idx);
            if (atom.element == Element::C && hydrogens != 3)
                || (atom.element != Element::C && hydrogens != 0)
            {
                return None;
            }
            Some((atom.element, atom.isotope, hydrogens))
        })
        .collect();
    terminals
        .iter()
        .enumerate()
        .any(|(i, a)| terminals[..i].contains(a))
}

/// Keep only potential tetrahedral centres resolved by the accurate CIP engine.
/// Failure or an unresolved comparison never authorizes a geometry assignment.
///
/// RDKit does not list every stereocentre as potential, so spiro, ring-fusion
/// and symmetric-ligand atoms are also considered. A lower-case r or s on an
/// unlisted atom depends on other centres: it is kept only if inverting that
/// atom alone gives a different molecule.
fn resolved_potential_centers(mol: &Molecule, wanted: &[AtomIdx]) -> Option<Vec<usize>> {
    use chematic_core::CipCode;
    let potential = chematic_smiles::rdkit_potential_tetrahedral_indices(mol).ok()?;
    let ring_flags = chematic_perception::ring_bond_flags(mol);
    let ring_bond_count = |idx: AtomIdx| {
        mol.neighbors(idx)
            .filter(|(_, bond)| ring_flags[bond.0 as usize])
            .count()
    };
    let classes = std::cell::OnceCell::new();
    // Other unlisted carbons can only be r or s: two branched ligands of one
    // topological class that differ in stereo alone.
    let paired_stereo_branches = |idx: AtomIdx| {
        if mol.atom(idx).element != Element::C {
            return false;
        }
        let branches: Vec<AtomIdx> = mol
            .neighbors(idx)
            .filter(|&(n, _)| mol.degree(n) > 1 && branch_has_stereo(mol, n, idx))
            .map(|(n, _)| n)
            .collect();
        if branches.len() < 2 {
            return false;
        }
        let classes = classes.get_or_init(|| chematic_smiles::topological_equivalence_classes(mol));
        branches.iter().enumerate().any(|(i, a)| {
            branches[..i]
                .iter()
                .any(|b| classes[a.0 as usize] == classes[b.0 as usize])
        })
    };
    let candidates: Vec<(usize, bool)> = wanted
        .iter()
        .filter_map(|&idx| {
            let listed = potential.contains(&(idx.0 as usize));
            (listed
                || ring_bond_count(idx) >= 3
                || (paired_stereo_branches(idx) && inversion_changes_molecule(mol, idx)))
            .then_some((idx.0 as usize, listed))
        })
        .collect();
    if candidates.is_empty() {
        return Some(Vec::new());
    }
    let ids: Vec<AtomIdx> = candidates.iter().map(|&(i, _)| AtomIdx(i as u32)).collect();
    let labels = chematic_chem::cip::assign_accurate_cip_for(mol, &ids).ok()?;
    Some(
        candidates
            .into_iter()
            .filter(|&(index, listed)| {
                let atom = AtomIdx(index as u32);
                match labels.iter().find(|&&(a, _)| a == atom) {
                    Some(&(_, CipCode::R | CipCode::S)) => true,
                    Some(&(_, CipCode::LowerR | CipCode::LowerS)) => {
                        listed || inversion_changes_molecule(mol, atom)
                    }
                    Some(_) => false,
                    // Two ring centres joined by an alkene can each depend on
                    // the other, so neither gets a label. A bridgehead (three
                    // ring bonds, as in bicyclo[1.1.1]pentane) stays rejected.
                    None => {
                        listed
                            && ring_bond_count(atom) == 2
                            && inversion_changes_molecule(mol, atom)
                    }
                }
            })
            .map(|(index, _)| index)
            .collect(),
    )
}

fn branch_has_stereo(mol: &Molecule, start: AtomIdx, without: AtomIdx) -> bool {
    let mut seen = vec![false; mol.atom_count()];
    seen[without.0 as usize] = true;
    seen[start.0 as usize] = true;
    let mut stack = vec![start];
    while let Some(atom) = stack.pop() {
        if mol.atom(atom).chirality.is_tetrahedral() {
            return true;
        }
        for (next, _) in mol.neighbors(atom) {
            if !std::mem::replace(&mut seen[next.0 as usize], true) {
                stack.push(next);
            }
        }
    }
    false
}

// Canonical SMILES is costly, so this runs only for unlisted r/s candidates.
fn inversion_changes_molecule(mol: &Molecule, idx: AtomIdx) -> bool {
    let mut other = mol.clone();
    let flipped = match mol.atom(idx).chirality {
        Chirality::Clockwise => Chirality::CounterClockwise,
        Chirality::CounterClockwise => Chirality::Clockwise,
        _ => return false,
    };
    other.set_chirality(idx, flipped);
    chematic_smiles::canonical_smiles(mol) != chematic_smiles::canonical_smiles(&other)
}

/// Find legacy-rejected centres that geometry, stereo symmetry, and accurate
/// CIP all support. Explicit unknowns and existing directions take precedence.
pub(super) fn candidate_centers(
    mol: &Molecule,
    conformer: &Coords3D,
    trial: &Molecule,
    assigned: &[(AtomIdx, Vec<u32>, Chirality)],
    checked: &[AtomIdx],
    kept_tags: Option<&[bool]>,
) -> Vec<AtomIdx> {
    let Some(tags) = kept_tags else {
        return Vec::new();
    };
    let mut rejected: Vec<_> = assigned
        .iter()
        .filter(|(idx, _, chirality)| {
            chirality.is_tetrahedral() && tags.get(idx.0 as usize) == Some(&false)
        })
        .map(|(idx, _, _)| *idx)
        .chain(
            checked
                .iter()
                .copied()
                .filter(|idx| tags.get(idx.0 as usize) == Some(&false)),
        )
        .collect();
    rejected.retain(|&idx| !duplicate_terminal_ligands(mol, idx));
    if rejected.is_empty()
        || mol.bonds().any(|(idx, _)| {
            mol.bond_stereo_is_unspecified(idx) || mol.bond_direction(idx).is_some()
        })
    {
        return Vec::new();
    }
    let has_double = mol.bonds().any(|(_, bond)| bond.order == BondOrder::Double);
    let ring_flags = chematic_perception::ring_bond_flags(mol);
    let in_ring = |idx: AtomIdx| {
        mol.neighbors(idx)
            .filter(|(_, bond)| ring_flags[bond.0 as usize])
            .take(2)
            .count()
            == 2
    };
    // Acyclic centres can become stereogenic when two ligand branches differ
    // only in already-retained tetrahedral stereo. They still have to pass
    // both symmetry/CIP checks below, including rechecking the final molecule.
    let has_retained_stereo = tags.iter().filter(|&&tag| tag).take(2).count() == 2;
    if !has_double && !rejected.iter().copied().any(in_ring) && !has_retained_stereo {
        return Vec::new();
    }
    let mut refinement_trial = trial.clone();
    if has_double {
        let xyz: Vec<_> = conformer.points.iter().map(|p| (p.x, p.y, p.z)).collect();
        apply_ez_directions_from_3d(&mut refinement_trial, &xyz);
    }
    // Without alkene directions or retained tetrahedral stereo, only a
    // ring-coupled centre can be resolved by the available evidence.
    let ring_evidence_only = !has_retained_stereo
        && !refinement_trial
            .bonds()
            .any(|(idx, _)| refinement_trial.bond_direction(idx).is_some());
    if ring_evidence_only && !rejected.iter().copied().any(in_ring) {
        return Vec::new();
    }
    let Some(resolved) = resolved_potential_centers(&refinement_trial, &rejected) else {
        return Vec::new();
    };
    rejected.retain(|idx| resolved.contains(&(idx.0 as usize)));
    if ring_evidence_only {
        // An acyclic carbon can depend on a ring centre, so it is kept only
        // next to a resolved one. Other acyclic elements stay rejected: RDKit
        // does not mark, for example, a charged sulfur there.
        let ring_resolved = rejected.iter().copied().any(in_ring);
        rejected
            .retain(|&idx| in_ring(idx) || (ring_resolved && mol.atom(idx).element == Element::C));
    }
    rejected
}

/// Remove fallback centres if they depend on provisional tags not retained.
pub(super) fn verify_centers(mol: &mut Molecule, conformer: &Coords3D, centers: &[AtomIdx]) {
    if centers.is_empty() {
        return;
    }
    let mut verified = mol.clone();
    let xyz: Vec<_> = conformer.points.iter().map(|p| (p.x, p.y, p.z)).collect();
    apply_ez_directions_from_3d(&mut verified, &xyz);
    let stable = resolved_potential_centers(&verified, centers).is_some_and(|indices| {
        centers
            .iter()
            .all(|idx| indices.contains(&(idx.0 as usize)))
    });
    if !stable {
        for &idx in centers {
            mol.set_chirality(idx, Chirality::None);
            mol.clear_stereo_neighbor_order(idx);
        }
    }
}

#[cfg(test)]
mod terminal_tests {
    use super::*;

    #[test]
    fn identical_terminals_are_skipped_but_isotopes_remain_distinct() {
        for (smiles, duplicate) in [
            ("CC(C)O", true),
            ("[13CH3]C(C)O", false),
            ("FC(F)(F)Cl", true),
            ("[18F]C(F)(Cl)Br", false),
        ] {
            let mol = chematic_smiles::parse(smiles).unwrap();
            assert_eq!(
                duplicate_terminal_ligands(&mol, AtomIdx(1)),
                duplicate,
                "{smiles}"
            );
        }
    }
}
