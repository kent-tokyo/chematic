//! Bounded, fail-closed recovery of ring- and alkene-coupled 3D stereo.
use super::*;

/// Keep only potential tetrahedral centres resolved by the accurate CIP engine.
/// Failure or an unresolved comparison never authorizes a geometry assignment.
fn resolved_potential_centers(mol: &Molecule, wanted: &[AtomIdx]) -> Option<Vec<usize>> {
    let potential: Vec<_> = chematic_smiles::rdkit_potential_tetrahedral_indices(mol)
        .ok()?
        .into_iter()
        .filter(|&index| wanted.iter().any(|idx| idx.0 as usize == index))
        .collect();
    if potential.is_empty() {
        return Some(Vec::new());
    }
    let labels =
        chematic_chem::cip::assign_cip_with_mode(mol, chematic_chem::cip::CipMode::Accurate)
            .ok()?;
    Some(
        potential
            .into_iter()
            .filter(|&index| {
                labels.assignments.iter().any(|&(atom, code)| {
                    atom.0 as usize == index
                        && matches!(
                            code,
                            chematic_core::CipCode::R
                                | chematic_core::CipCode::S
                                | chematic_core::CipCode::LowerR
                                | chematic_core::CipCode::LowerS
                        )
                })
            })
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
