//! Bounded, fail-closed recovery of coupled 3D tetrahedral and alkene stereo.
use super::*;

/// Keep only potential tetrahedral centres resolved by the accurate CIP engine.
/// Failure or an unresolved comparison never authorizes a geometry assignment.
fn resolved_potential_centers(mol: &Molecule) -> Option<Vec<usize>> {
    let potential = chematic_smiles::rdkit_potential_tetrahedral_indices(mol).ok()?;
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
    let rejected: Vec<_> = assigned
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
        || !mol.bonds().any(|(_, bond)| bond.order == BondOrder::Double)
        || mol.bonds().any(|(idx, _)| {
            mol.bond_stereo_is_unspecified(idx) || mol.bond_direction(idx).is_some()
        })
    {
        return Vec::new();
    }
    let mut refinement_trial = trial.clone();
    let xyz: Vec<_> = conformer.points.iter().map(|p| (p.x, p.y, p.z)).collect();
    apply_ez_directions_from_3d(&mut refinement_trial, &xyz);
    if !refinement_trial
        .bonds()
        .any(|(idx, _)| refinement_trial.bond_direction(idx).is_some())
    {
        return Vec::new();
    }
    let Some(resolved) = resolved_potential_centers(&refinement_trial) else {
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
    let stable = verified
        .bonds()
        .any(|(idx, _)| verified.bond_direction(idx).is_some())
        && resolved_potential_centers(&verified).is_some_and(|indices| {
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
