//! Bounded MMFF94 retry for the lowest-energy unfinished quality candidate.

use chematic_core::{AtomIdx, Coords3D, Molecule, Point3};

use crate::stereo_constraints::verify_stereo;

use super::{RdkitMmffConformer, optimize_mmff_conformer_at_position};

/// Accept a refined geometry only when every declared stereochemical
/// constraint remains evaluable and satisfied. The adaptive retry APIs share
/// this gate with the quality profile.
pub(super) fn stereo_safe_retry(mh: &Molecule, coords: &[[f64; 3]]) -> bool {
    if !mh.stereo_groups().is_empty()
        || coords.len() != mh.atom_count()
        || !coords.iter().flatten().all(|value| value.is_finite())
    {
        return false;
    }
    let geometry = Coords3D {
        points: coords
            .iter()
            .map(|&[x, y, z]| Point3::new(x, y, z))
            .collect(),
    };
    let stereo = verify_stereo(mh, &geometry);
    stereo.n_violations() == 0 && stereo.n_unevaluable() == 0
}

// Use the third ligand to define a direction that rotates with the molecule.
// With three collinear ligands no stable intrinsic direction is available.
fn aromatic_retry_direction(u: [f64; 3], w: [f64; 3]) -> Option<[f64; 3]> {
    let u2: f64 = u.iter().map(|x| x * x).sum();
    let w2: f64 = w.iter().map(|x| x * x).sum();
    if !u2.is_finite() || !w2.is_finite() || u2 == 0.0 || w2 == 0.0 {
        return None;
    }
    let projection = u.iter().zip(w).map(|(x, y)| x * y).sum::<f64>() / u2;
    let perpendicular = core::array::from_fn::<_, 3, _>(|i| w[i] - projection * u[i]);
    let length = perpendicular.iter().map(|x| x * x).sum::<f64>().sqrt();
    if !length.is_finite() || length <= 1e-8 * w2.sqrt() {
        return None;
    }
    Some(perpendicular.map(|x| x / length))
}

/// Escape near-linear three-coordinate nitrogen or supported aromatic carbon
/// geometries with one bounded minimization. Retain the original on failure.
pub(super) fn repair_near_linear_centers(
    mh: &Molecule,
    candidate: &mut RdkitMmffConformer,
    retry_iters: u32,
) {
    if retry_iters == 0
        || candidate.status == 0
        || !candidate.energy.is_finite()
        || candidate.coords.len() != mh.atom_count()
        || candidate.coords.iter().flatten().any(|x| !x.is_finite())
    {
        return;
    }
    for (center, _) in mh.atoms() {
        let Some((aromatic_carbon, neighbors)) = near_linear_repair_center(mh, center) else {
            continue;
        };
        let j = center.0 as usize;
        for a in 0..neighbors.len() {
            for b in a + 1..neighbors.len() {
                let Some(displacement) = near_linear_displacement(
                    &candidate.coords,
                    j,
                    &neighbors,
                    (a, b),
                    aromatic_carbon,
                ) else {
                    continue;
                };
                let mut coords = candidate.coords.clone();
                for d in 0..3 {
                    coords[j][d] += displacement[d];
                }
                accept_near_linear_retry(mh, candidate, coords, retry_iters);
                return;
            }
        }
    }
}

/// A three-coordinate N, or a neutral aromatic C with two aromatic bonds and
/// one single bond, with its neighbor indices and whether it is that carbon.
fn near_linear_repair_center(mh: &Molecule, center: AtomIdx) -> Option<(bool, Vec<usize>)> {
    let atom = mh.atom(center);
    let nitrogen = atom.element.atomic_number() == 7;
    let carbon_candidate = atom.element.atomic_number() == 6 && atom.aromatic && atom.charge == 0;
    if !nitrogen && !carbon_candidate {
        return None;
    }
    let links: Vec<_> = mh.neighbors(center).collect();
    if links.len() != 3 {
        return None;
    }
    let count = |order| {
        links
            .iter()
            .filter(|(_, bond)| mh.bond(*bond).order == order)
            .count()
    };
    let aromatic_carbon = carbon_candidate
        && count(chematic_core::BondOrder::Aromatic) == 2
        && count(chematic_core::BondOrder::Single) == 1;
    if !nitrogen && !aromatic_carbon {
        return None;
    }
    Some((
        aromatic_carbon,
        links.iter().map(|(idx, _)| idx.0 as usize).collect(),
    ))
}

/// The 0.02 Å push for a center whose neighbor pair `(a, b)` is near-linear,
/// or `None` when that pair is not near-linear or has no usable direction.
fn near_linear_displacement(
    coords: &[[f64; 3]],
    j: usize,
    neighbors: &[usize],
    (a, b): (usize, usize),
    aromatic_carbon: bool,
) -> Option<[f64; 3]> {
    let u = core::array::from_fn::<_, 3, _>(|d| coords[neighbors[a]][d] - coords[j][d]);
    let v = core::array::from_fn::<_, 3, _>(|d| coords[neighbors[b]][d] - coords[j][d]);
    let unorm = u.iter().map(|x| x * x).sum::<f64>().sqrt();
    let vnorm = v.iter().map(|x| x * x).sum::<f64>().sqrt();
    if !unorm.is_finite() || !vnorm.is_finite() || unorm == 0.0 || vnorm == 0.0 {
        return None;
    }
    let cosine = u.iter().zip(v).map(|(x, y)| x * y).sum::<f64>() / (unorm * vnorm);
    if cosine >= -0.9999 {
        return None;
    }
    if aromatic_carbon {
        let third = neighbors[3 - a - b];
        let w = core::array::from_fn(|d| coords[third][d] - coords[j][d]);
        return aromatic_retry_direction(u, w).map(|direction| direction.map(|c| 0.02 * c));
    }
    let axis = (0..3)
        .min_by(|&x, &y| u[x].abs().total_cmp(&u[y].abs()))
        .unwrap();
    let mut basis = [0.0; 3];
    basis[axis] = 1.0;
    let cross = [
        u[1] * basis[2] - u[2] * basis[1],
        u[2] * basis[0] - u[0] * basis[2],
        u[0] * basis[1] - u[1] * basis[0],
    ];
    let length = cross.iter().map(|x| x * x).sum::<f64>().sqrt();
    Some(cross.map(|x| 0.02 * x / length))
}

/// Minimize the displaced coordinates once and replace `candidate` only if
/// the result converged, is no higher in energy, keeps stereo, and has a
/// small gradient at the returned coordinates.
fn accept_near_linear_retry(
    mh: &Molecule,
    candidate: &mut RdkitMmffConformer,
    coords: Vec<[f64; 3]>,
    retry_iters: u32,
) {
    let Ok(field) = chematic_ff::rdkit_mmff::RdkitMmffField::new(mh, &coords, 100.0, true) else {
        return;
    };
    let mut retry = optimize_mmff_conformer_at_position(&field, coords, retry_iters);
    if retry.status != 0
        || !retry.energy.is_finite()
        || retry.energy > candidate.energy
        || !stereo_safe_retry(mh, &retry.coords)
    {
        return;
    }
    let Ok(final_field) =
        chematic_ff::rdkit_mmff::RdkitMmffField::new(mh, &retry.coords, 100.0, true)
    else {
        return;
    };
    let flat = retry.coords.as_flattened();
    let final_energy = final_field.energy(flat);
    if !final_energy.is_finite() || final_energy > candidate.energy {
        return;
    }
    let mut gradient = vec![0.0; flat.len()];
    final_field.gradient(flat, &mut gradient);
    if gradient.iter().all(|x| x.is_finite() && x.abs() <= 0.01) {
        retry.energy = final_energy;
        *candidate = retry;
    }
}

pub(super) fn refine_unfinished_quality_minimum(
    mh: &Molecule,
    mut candidates: Vec<RdkitMmffConformer>,
    max_iters: u32,
) -> Vec<RdkitMmffConformer> {
    let retry_iters = max_iters.saturating_mul(2);
    if retry_iters == 0 {
        return candidates;
    }
    let Some(best_index) = lowest_unfinished_index(&candidates) else {
        return candidates;
    };
    let best = &candidates[best_index];
    let Ok(field) = chematic_ff::rdkit_mmff::RdkitMmffField::new(mh, &best.coords, 100.0, true)
    else {
        return candidates;
    };
    let retry = optimize_mmff_conformer_at_position(&field, best.coords.clone(), retry_iters);
    if retry.status == 0
        && retry.energy.is_finite()
        && retry.energy <= best.energy
        && stereo_safe_retry(mh, &retry.coords)
    {
        candidates[best_index] = retry;
    }
    candidates
}

/// Continue up to `retry_candidates` unfinished conformers, in ascending
/// energy order. Preserve output order and only accept a finite, non-increasing
/// energy geometry with evaluable declared stereo. An unfinished but improved
/// retry retains its unfinished status.
pub(super) fn refine_unfinished_quality_candidates(
    mh: &Molecule,
    mut candidates: Vec<RdkitMmffConformer>,
    retry_iters: u32,
    retry_candidates: usize,
) -> Vec<RdkitMmffConformer> {
    if retry_iters == 0 || retry_candidates == 0 {
        return candidates;
    }
    let mut indices: Vec<_> = candidates
        .iter()
        .enumerate()
        .filter(|(_, c)| {
            c.status != 0
                && c.energy.is_finite()
                && c.coords.len() == mh.atom_count()
                && c.coords.iter().flatten().all(|x| x.is_finite())
        })
        .map(|(index, _)| index)
        .collect();
    indices.sort_by(|&a, &b| candidates[a].energy.total_cmp(&candidates[b].energy));
    indices.truncate(retry_candidates);
    for index in indices {
        let original = &candidates[index];
        let Ok(field) =
            chematic_ff::rdkit_mmff::RdkitMmffField::new(mh, &original.coords, 100.0, true)
        else {
            continue;
        };
        let original_energy = field.energy(original.coords.as_flattened());
        if !original_energy.is_finite() {
            continue;
        }
        let retry =
            optimize_mmff_conformer_at_position(&field, original.coords.clone(), retry_iters);
        if retry.status >= 0
            && retry.energy.is_finite()
            && retry.energy <= original.energy
            && retry.energy <= original_energy
            && stereo_safe_retry(mh, &retry.coords)
        {
            candidates[index] = retry;
        }
    }
    candidates
}

/// Demote reported convergence when a fresh MMFF field gives a non-finite or
/// excessive gradient at the actual returned coordinates. Failed field setup
/// and invalid coordinates are also treated as unfinished, never converged.
pub(super) fn check_quality_gradients(
    mh: &Molecule,
    candidates: &mut [RdkitMmffConformer],
    max_gradient: f64,
) {
    for candidate in candidates.iter_mut().filter(|c| c.status == 0) {
        if !candidate.energy.is_finite()
            || candidate.coords.len() != mh.atom_count()
            || candidate.coords.iter().flatten().any(|x| !x.is_finite())
        {
            candidate.status = 1;
            continue;
        }
        let Ok(field) =
            chematic_ff::rdkit_mmff::RdkitMmffField::new(mh, &candidate.coords, 100.0, true)
        else {
            candidate.status = 1;
            continue;
        };
        let flat = candidate.coords.as_flattened();
        if !field.energy(flat).is_finite() {
            candidate.status = 1;
            continue;
        }
        let mut gradient = vec![0.0; flat.len()];
        field.gradient(flat, &mut gradient);
        if gradient
            .iter()
            .any(|g| !g.is_finite() || g.abs() > max_gradient)
        {
            candidate.status = 1;
        }
    }
}

fn lowest_unfinished_index(candidates: &[RdkitMmffConformer]) -> Option<usize> {
    candidates
        .iter()
        .enumerate()
        .filter(|(_, candidate)| candidate.status != 0 && candidate.energy.is_finite())
        .min_by(|(_, left), (_, right)| left.energy.total_cmp(&right.energy))
        .map(|(index, _)| index)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn aromatic_retry_direction_rotates_and_rejects_collinearity() {
        let direction = aromatic_retry_direction([2.0, 0.0, 0.0], [1.0, 3.0, 0.0]).unwrap();
        assert_eq!(direction, [0.0, 1.0, 0.0]);
        let rotated = aromatic_retry_direction([0.0, 2.0, 0.0], [-3.0, 1.0, 0.0]).unwrap();
        assert_eq!(rotated, [-1.0, 0.0, 0.0]);
        assert!(aromatic_retry_direction([2.0, 0.0, 0.0], [3.0, 1e-10, 0.0]).is_none());
        assert!(aromatic_retry_direction([0.0; 3], [1.0, 0.0, 0.0]).is_none());
    }

    #[test]
    fn adaptive_retry_rejects_mirrored_and_planar_stereo() {
        let mol = chematic_smiles::parse("F[C@](Cl)(Br)I").unwrap();
        let coords = [
            [1.0, 1.0, 1.0],
            [0.0, 0.0, 0.0],
            [1.0, -1.0, -1.0],
            [-1.0, 1.0, -1.0],
            [-1.0, -1.0, 1.0],
        ];
        let mirrored = coords.map(|point| [-point[0], point[1], point[2]]);
        assert_ne!(
            stereo_safe_retry(&mol, &coords),
            stereo_safe_retry(&mol, &mirrored)
        );
        assert!(!stereo_safe_retry(
            &mol,
            &coords.map(|point| [point[0], point[1], 0.0])
        ));
        assert!(!stereo_safe_retry(&mol, &coords[..4]));
    }

    #[test]
    fn gradient_check_demotes_reproduced_false_convergence() {
        let json: serde_json::Value = serde_json::from_str(include_str!(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/tests/fixtures/rdkit-false-convergence.json"
        )))
        .unwrap();
        let mol = chematic_chem::add_hydrogens(
            &chematic_smiles::parse(json["smiles"].as_str().unwrap()).unwrap(),
        );
        let coords: Vec<[f64; 3]> = serde_json::from_value(json["coords"].clone()).unwrap();
        let energy = json["chematic_energy"].as_f64().unwrap();
        let mut candidates = vec![RdkitMmffConformer {
            coords: coords.clone(),
            status: 0,
            energy,
        }];
        let field =
            chematic_ff::rdkit_mmff::RdkitMmffField::new(&mol, &coords, 100.0, true).unwrap();
        let mut gradient = vec![0.0; 3 * coords.len()];
        field.gradient(coords.as_flattened(), &mut gradient);
        assert!(gradient.iter().any(|g| g.abs() > 1000.0));
        check_quality_gradients(&mol, &mut candidates, 0.01);
        assert_eq!(candidates[0].status, 1);
        assert_eq!(candidates[0].coords, coords);
        assert_eq!(candidates[0].energy, energy);
    }

    #[test]
    fn gradient_check_fails_closed_on_bad_coordinates() {
        let mol = chematic_smiles::parse("CC").unwrap();
        let mut candidates = vec![
            RdkitMmffConformer {
                coords: vec![],
                status: 0,
                energy: 0.0,
            },
            RdkitMmffConformer {
                coords: vec![[f64::NAN, 0.0, 0.0]; 2],
                status: 0,
                energy: 0.0,
            },
        ];
        check_quality_gradients(&mol, &mut candidates, 0.01);
        assert!(candidates.iter().all(|c| c.status == 1));
    }

    #[test]
    fn gradient_demotions_change_selection_before_truncation() {
        let mol = chematic_chem::add_hydrogens(&chematic_smiles::parse("CCO").unwrap());
        let options = super::super::RdkitEmbedOptions::default();
        let good = super::super::rdkit_embed_multiple_confs_mmff(&mol, 1, &options, 500)
            .unwrap()
            .remove(0);
        assert_eq!(good.status, 0);
        let mut bad = good.clone();
        bad.coords[0][0] += 20.0;
        bad.energy = good.energy + 1.0;
        let mut other = good.clone();
        other.energy = good.energy + 2.0;
        let mut batch = vec![good, bad, other];
        check_quality_gradients(&mol, &mut batch, 0.01);
        assert_eq!(
            batch.iter().map(|c| c.status).collect::<Vec<_>>(),
            [0, 1, 0]
        );
        let selected = super::super::select_quality_candidates(batch, Vec::new(), 2);
        assert_eq!(selected.len(), 2);
        assert!(selected.iter().all(|c| c.status == 0));
        assert!(selected[1].energy > selected[0].energy + 1.0);
    }

    #[test]
    fn retry_selection_skips_converged_minimum() {
        let candidate = |energy, status| RdkitMmffConformer {
            coords: vec![],
            status,
            energy,
        };
        let candidates = [
            candidate(-10.0, 0),
            candidate(-7.0, 1),
            candidate(-9.0, 1),
            candidate(f64::NAN, 1),
        ];
        assert_eq!(lowest_unfinished_index(&candidates), Some(2));
        assert_eq!(lowest_unfinished_index(&candidates[..1]), None);
    }
}
