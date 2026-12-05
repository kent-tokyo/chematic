//! Stereo-safe checked MMFF optimization and rejection diagnostics.

use super::*;

// The shared field contains only nonbonded pairs whose initial distance is at
// most 100 A. If the sum of the bounding-box side lengths is strictly below
// that cutoff, all pairs are within it and the list is geometry-independent.
// The margin makes the fast path conservative at floating-point boundaries.
fn all_pairs_within_nonbonded_cutoff(coords: &[[f64; 3]]) -> bool {
    if coords.is_empty() || coords.iter().flatten().any(|v| !v.is_finite()) {
        return false;
    }
    let mut min = [f64::INFINITY; 3];
    let mut max = [f64::NEG_INFINITY; 3];
    for point in coords {
        for axis in 0..3 {
            min[axis] = min[axis].min(point[axis]);
            max[axis] = max[axis].max(point[axis]);
        }
    }
    (0..3).map(|axis| max[axis] - min[axis]).sum::<f64>() < 99.999
}

#[derive(Default)]
pub(super) struct RejectionCounts {
    pub stereo_violated: usize,
    pub stereo_unevaluable: usize,
    pub invalid_coordinates: usize,
}

pub(super) struct TrackedOptimization {
    pub conformers: Vec<RdkitMmffConformer>,
    pub rejected: RejectionCounts,
    pub retained: Vec<bool>,
    pub input_indices: Vec<usize>,
}

pub(super) fn optimize_checked_ensemble_with_field(
    mh: &Molecule,
    embedded: Vec<Vec<[f64; 3]>>,
    max_iters: u32,
    field: &chematic_ff::rdkit_mmff::RdkitMmffField,
) -> Result<Vec<RdkitMmffConformer>, RdkitEmbedMmffError> {
    Ok(optimize_checked_ensemble_with_rejections(mh, embedded, max_iters, field)?.0)
}

pub(super) fn optimize_checked_ensemble_with_rejections(
    mh: &Molecule,
    embedded: Vec<Vec<[f64; 3]>>,
    max_iters: u32,
    field: &chematic_ff::rdkit_mmff::RdkitMmffField,
) -> Result<(Vec<RdkitMmffConformer>, RejectionCounts), RdkitEmbedMmffError> {
    let result = optimize_checked_ensemble_tracked(mh, embedded, max_iters, field)?;
    Ok((result.conformers, result.rejected))
}

/// Like [`optimize_checked_ensemble_with_rejections`], and also reports, per
/// returned conformer, whether the optimized geometry was replaced by its
/// original embedding because minimization violated declared stereo.
pub(super) fn optimize_checked_ensemble_tracked(
    mh: &Molecule,
    embedded: Vec<Vec<[f64; 3]>>,
    max_iters: u32,
    field: &chematic_ff::rdkit_mmff::RdkitMmffField,
) -> Result<TrackedOptimization, RdkitEmbedMmffError> {
    let first_is_compact = embedded
        .first()
        .is_some_and(|c| all_pairs_within_nonbonded_cutoff(c));
    // Limit retained per-conformer fields while preserving input order and
    // parallel optimization within each chunk. Compact conformers share the
    // first field; noncompact conformers get their own pair list.
    const FIELD_CHUNK: usize = 16;
    let mut conformers = Vec::with_capacity(embedded.len());
    let mut rejected = RejectionCounts::default();
    let mut retained = Vec::with_capacity(embedded.len());
    let mut input_indices = Vec::with_capacity(embedded.len());
    for (chunk_number, chunk) in embedded.chunks(FIELD_CHUNK).enumerate() {
        let offset = chunk_number * FIELD_CHUNK;
        let owned_fields = chunk
            .iter()
            .enumerate()
            .map(|(local_index, coords)| {
                if offset + local_index == 0
                    || (first_is_compact && all_pairs_within_nonbonded_cutoff(coords))
                {
                    Ok(None)
                } else {
                    chematic_ff::rdkit_mmff::RdkitMmffField::new(mh, coords, 100.0, true)
                        .map(Some)
                        .map_err(|error| RdkitEmbedMmffError::ForceField(error.to_string()))
                }
            })
            .collect::<Result<Vec<_>, _>>()?;
        let fields: Vec<_> = owned_fields
            .iter()
            .map(|item| item.as_ref().unwrap_or(field))
            .collect();
        // The cached optimizer result can be finite even when the actual
        // input energy is not; do not infer validity from its status.
        for (local_index, (coords, field)) in chunk.iter().zip(&fields).enumerate() {
            if coords.len() == mh.atom_count()
                && coords.iter().flatten().all(|value| value.is_finite())
                && !field.energy(coords.as_flattened()).is_finite()
            {
                let index = offset + local_index;
                return Err(RdkitEmbedMmffError::ForceField(format!(
                    "non-finite MMFF energy for input conformer {index}"
                )));
            }
        }
        #[cfg(not(all(target_arch = "wasm32", target_os = "unknown")))]
        let optimized: Vec<_> = chunk
            .par_iter()
            .zip(fields.par_iter())
            .map(|(coords, field)| optimize_mmff_conformer(field, coords.clone(), max_iters))
            .collect();
        #[cfg(all(target_arch = "wasm32", target_os = "unknown"))]
        let optimized: Vec<_> = chunk
            .iter()
            .zip(fields.iter())
            .map(|(coords, field)| optimize_mmff_conformer(field, coords.clone(), max_iters))
            .collect();
        for (local_index, ((candidate, original), field)) in
            optimized.into_iter().zip(chunk).zip(fields).enumerate()
        {
            if let Some((mut candidate, kept_original)) = select_checked_candidate(
                mh,
                candidate,
                original.clone(),
                &mut rejected,
                |coords| field.energy(coords.as_flattened()),
            )? {
                let actual_energy = field.energy(candidate.coords.as_flattened());
                if !actual_energy.is_finite() {
                    let index = offset + local_index;
                    return Err(RdkitEmbedMmffError::ForceField(format!(
                        "non-finite MMFF energy for returned conformer {index}"
                    )));
                }
                // Evaluate with this conformer's prepared nonbonded pairs,
                // not the optimizer's possibly stale trial-distance cache.
                candidate.energy = actual_energy;
                conformers.push(candidate);
                retained.push(kept_original);
                input_indices.push(offset + local_index);
            }
        }
    }
    validate_converged_gradients(mh, &mut conformers)?;
    Ok(TrackedOptimization {
        conformers,
        rejected,
        retained,
        input_indices,
    })
}

fn validate_converged_gradients(
    mh: &Molecule,
    conformers: &mut [RdkitMmffConformer],
) -> Result<(), RdkitEmbedMmffError> {
    for conformer in conformers {
        if conformer.status != 0 {
            continue;
        }
        if !conformer.energy.is_finite()
            || conformer
                .coords
                .iter()
                .flatten()
                .any(|value| !value.is_finite())
        {
            conformer.status = 1;
            continue;
        }
        let field =
            chematic_ff::rdkit_mmff::RdkitMmffField::new(mh, &conformer.coords, 100.0, true)
                .map_err(|error| RdkitEmbedMmffError::ForceField(error.to_string()))?;
        let coordinates = conformer.coords.as_flattened();
        let mut gradient = vec![0.0; coordinates.len()];
        field.gradient(coordinates, &mut gradient);
        if gradient
            .iter()
            .any(|value| !value.is_finite() || value.abs() > 0.01)
        {
            conformer.status = 1;
        }
    }
    Ok(())
}

/// Select the optimized conformer or its stereo-safe original. A non-finite
/// energy is an error for the entire batch: returning NaN or silently losing a
/// conformer would make the report's denominator and energy unreliable.
fn select_checked_candidate(
    mh: &Molecule,
    candidate: RdkitMmffConformer,
    original: Vec<[f64; 3]>,
    rejected: &mut RejectionCounts,
    original_energy: impl FnOnce(&[[f64; 3]]) -> f64,
) -> Result<Option<(RdkitMmffConformer, bool)>, RdkitEmbedMmffError> {
    if !candidate.energy.is_finite() {
        return Err(RdkitEmbedMmffError::ForceField(
            "non-finite MMFF energy after optimization".into(),
        ));
    }
    if stereo_safe_retry(mh, &candidate.coords) {
        return Ok(Some((candidate, false)));
    }
    if !stereo_safe_retry(mh, &original) {
        count_rejected_original(mh, &original, rejected);
        return Ok(None);
    }
    let energy = original_energy(&original);
    if !energy.is_finite() {
        return Err(RdkitEmbedMmffError::ForceField(
            "non-finite MMFF energy for retained embedding".into(),
        ));
    }
    Ok(Some((
        RdkitMmffConformer {
            coords: original,
            status: 1,
            energy,
        },
        true,
    )))
}

fn count_rejected_original(mh: &Molecule, coords: &[[f64; 3]], counts: &mut RejectionCounts) {
    use crate::coords::{Coords3D, Point3};
    use crate::stereo_constraints::verify_stereo;
    if coords.len() != mh.atom_count() || coords.iter().flatten().any(|v| !v.is_finite()) {
        counts.invalid_coordinates += 1;
        return;
    }
    let geometry = Coords3D {
        points: coords
            .iter()
            .map(|&[x, y, z]| Point3::new(x, y, z))
            .collect(),
    };
    let stereo = verify_stereo(mh, &geometry);
    if stereo.n_violations() != 0 {
        counts.stereo_violated += 1;
    } else if stereo.n_unevaluable() != 0 {
        counts.stereo_unevaluable += 1;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn nonbonded_field_sharing_is_conservative_and_translation_invariant() {
        assert!(!all_pairs_within_nonbonded_cutoff(&[]));
        assert!(all_pairs_within_nonbonded_cutoff(&[
            [1000.0, 0.0, 0.0],
            [1002.0, 1.0, -1.0]
        ]));
        assert!(!all_pairs_within_nonbonded_cutoff(&[
            [0.0; 3],
            [100.0, 0.0, 0.0]
        ]));
        assert!(!all_pairs_within_nonbonded_cutoff(&[
            [0.0; 3],
            [f64::NAN, 0.0, 0.0]
        ]));
        // A box can be noncompact even when its points are within 100 A;
        // that case conservatively builds a fresh field.
        assert!(!all_pairs_within_nonbonded_cutoff(&[
            [0.0; 3],
            [40.0, 40.0, 40.0]
        ]));
    }

    #[test]
    fn checked_selection_rejects_nonfinite_energies_in_both_paths() {
        let mh = chematic_chem::add_hydrogens(&chematic_smiles::parse("C[C@H](O)F").unwrap());
        let original = etkdg_embed_multiple_confs_corrected(&mh, 1, &RdkitEmbedOptions::default())
            .unwrap()
            .remove(0);
        let mirror: Vec<_> = original.iter().map(|&[x, y, z]| [-x, y, z]).collect();
        assert!(stereo_safe_retry(&mh, &original));
        assert!(!stereo_safe_retry(&mh, &mirror));
        for energy in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let candidate = RdkitMmffConformer {
                coords: original.clone(),
                status: 1,
                energy,
            };
            let err = select_checked_candidate(
                &mh,
                candidate,
                original.clone(),
                &mut RejectionCounts::default(),
                |_| panic!("unexpected fallback"),
            )
            .unwrap_err();
            assert!(err.to_string().contains("after optimization"), "{err}");

            let candidate = RdkitMmffConformer {
                coords: mirror.clone(),
                status: 1,
                energy: 1.0,
            };
            let err = select_checked_candidate(
                &mh,
                candidate,
                original.clone(),
                &mut RejectionCounts::default(),
                |_| energy,
            )
            .unwrap_err();
            assert!(err.to_string().contains("retained embedding"), "{err}");
        }
        let candidate = RdkitMmffConformer {
            coords: mirror,
            status: 1,
            energy: 1.0,
        };
        let (kept, retained) = select_checked_candidate(
            &mh,
            candidate,
            original.clone(),
            &mut RejectionCounts::default(),
            |_| -2.0,
        )
        .unwrap()
        .unwrap();
        assert!(retained);
        assert_eq!(kept.coords, original);
        assert_eq!(kept.energy, -2.0);
    }

    #[test]
    fn checked_mmff_reports_rejected_inverted_stereo_without_changing_output() {
        let mh = chematic_chem::add_hydrogens(&chematic_smiles::parse("C[C@H](O)F").unwrap());
        let options = RdkitEmbedOptions::default();
        let coords = etkdg_embed_multiple_confs_corrected(&mh, 1, &options)
            .unwrap()
            .remove(0);
        let mirror: Vec<_> = coords.iter().map(|&[x, y, z]| [-x, y, z]).collect();
        assert!(stereo_safe_retry(&mh, &coords));
        assert!(!stereo_safe_retry(&mh, &mirror));
        let field =
            chematic_ff::rdkit_mmff::RdkitMmffField::new(&mh, &coords, 100.0, true).unwrap();
        let input = vec![coords, mirror];
        let expected = optimize_checked_ensemble_with_field(&mh, input.clone(), 0, &field).unwrap();
        let report = optimize_embedded_checked_diagnostics(&mh, input, 0, 0).unwrap();
        assert_eq!(report.embedded, 2);
        assert_eq!(report.stereo_violated, Some(1));
        assert_eq!(report.stereo_unevaluable, Some(0));
        assert_eq!(report.invalid_coordinates, Some(0));
        assert_eq!(report.conformers.len(), 1);
        assert_eq!(report.conformers[0].coords, expected[0].coords);
        assert_eq!(report.conformers[0].status, expected[0].status);
        assert_eq!(report.conformers[0].energy, Some(expected[0].energy));
    }

    #[test]
    fn rejection_classifier_distinguishes_invalid_coordinates() {
        let mh = chematic_chem::add_hydrogens(&chematic_smiles::parse("CCO").unwrap());
        let mut counts = RejectionCounts::default();
        count_rejected_original(&mh, &[], &mut counts);
        count_rejected_original(
            &mh,
            &vec![[f64::NAN, 0.0, 0.0]; mh.atom_count()],
            &mut counts,
        );
        assert_eq!(counts.invalid_coordinates, 2);
        assert_eq!(counts.stereo_violated, 0);
        assert_eq!(counts.stereo_unevaluable, 0);
    }

    #[test]
    fn rejection_classifier_distinguishes_degenerate_stereo() {
        let mh = chematic_chem::add_hydrogens(&chematic_smiles::parse("C[C@H](O)F").unwrap());
        let mut counts = RejectionCounts::default();
        count_rejected_original(&mh, &vec![[0.0; 3]; mh.atom_count()], &mut counts);
        assert_eq!(counts.stereo_unevaluable, 1);
        assert_eq!(counts.stereo_violated, 0);
        assert_eq!(counts.invalid_coordinates, 0);
    }
}
