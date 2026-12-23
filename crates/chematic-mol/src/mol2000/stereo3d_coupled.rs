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
/// RDKit does not list every spiro or ring-fusion centre as potential, so an
/// atom with three or more ring bonds is also considered. Such an atom is kept
/// only for a true R or S label: a lower-case r or s depends on other centres
/// and is not enough on its own.
fn resolved_potential_centers(mol: &Molecule, wanted: &[AtomIdx]) -> Option<Vec<usize>> {
    use chematic_core::CipCode;
    let potential = chematic_smiles::rdkit_potential_tetrahedral_indices(mol).ok()?;
    let ring_flags = chematic_perception::ring_bond_flags(mol);
    let candidates: Vec<(usize, bool)> = wanted
        .iter()
        .filter_map(|&idx| {
            let listed = potential.contains(&(idx.0 as usize));
            let ring_bonds = mol
                .neighbors(idx)
                .filter(|(_, bond)| ring_flags[bond.0 as usize])
                .count();
            (listed || ring_bonds >= 3).then_some((idx.0 as usize, listed))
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
                labels.iter().any(|&(atom, code)| {
                    atom.0 as usize == index
                        && match code {
                            CipCode::R | CipCode::S => true,
                            CipCode::LowerR | CipCode::LowerS => listed,
                            _ => false,
                        }
                })
            })
            .map(|(index, _)| index)
            .collect(),
    )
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
    if !refinement_trial
        .bonds()
        .any(|(idx, _)| refinement_trial.bond_direction(idx).is_some())
    {
        if !has_retained_stereo {
            rejected.retain(|idx| in_ring(*idx));
        }
        if rejected.is_empty() {
            return Vec::new();
        }
    }
    let Some(resolved) = resolved_potential_centers(&refinement_trial, &rejected) else {
        return Vec::new();
    };
    rejected
        .into_iter()
        .filter(|idx| resolved.contains(&(idx.0 as usize)))
        .collect()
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
