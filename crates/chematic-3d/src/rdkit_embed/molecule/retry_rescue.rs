//! Retry-based MMFF rescue profiles for generated ensembles.

use super::*;

/// Generate and optimize an ETKDG ensemble, then retry only high-gradient
/// candidates when no initial candidate converged.
///
/// Unlike the energy-only rescue, this profile uses RDKit's normalized final
/// BFGS gradient test to avoid spending extra work on candidates that are
/// already close to a stationary point. Candidate ranking remains
/// `(energy, candidate index)`, and a retry is retained only if its energy is
/// finite and no higher than the initial result and declared stereo remains valid.
/// Enhanced stereo groups are rejected; the initial pass is not certified by
/// the retry's stereo check.
#[allow(clippy::too_many_arguments)]
pub fn rdkit_embed_multiple_confs_mmff_gradient_rescue(
    mh: &Molecule,
    num_confs: usize,
    o: &RdkitEmbedOptions,
    initial_max_iters: u32,
    retry_max_iters: u32,
    retry_candidates: usize,
    minimum_gradient_test: f64,
) -> Result<Vec<RdkitMmffConformer>, RdkitEmbedMmffError> {
    checked_fallback::reject_enhanced_stereo(mh)?;
    if !minimum_gradient_test.is_finite() || minimum_gradient_test < 0.0 {
        return Err(RdkitEmbedMmffError::ForceField(
            "minimum gradient test must be finite and non-negative".into(),
        ));
    }
    let conformers = rdkit_embed_multiple_confs(mh, num_confs, o)?;
    let Some(first) = conformers.first() else {
        return Ok(Vec::new());
    };
    let field = chematic_ff::rdkit_mmff::RdkitMmffField::new(mh, first, 100.0, true)
        .map_err(|error| RdkitEmbedMmffError::ForceField(error.to_string()))?;
    let mut detailed = optimize_mmff_conformers_detailed(&field, conformers, initial_max_iters);

    if retry_candidates == 0
        || retry_max_iters == 0
        || detailed.iter().any(|result| result.conformer.status == 0)
    {
        return Ok(detailed
            .into_iter()
            .map(|result| result.conformer)
            .collect());
    }

    let mut retry_indices: Vec<usize> = detailed
        .iter()
        .enumerate()
        .filter_map(|(index, result)| {
            let conformer = &result.conformer;
            (conformer.status != 0
                && conformer.energy.is_finite()
                && result
                    .final_gradient_test
                    .is_some_and(|test| test >= minimum_gradient_test))
            .then_some(index)
        })
        .collect();
    // Stable sort over ascending indices: equal energies keep index order.
    retry_indices.sort_by(|&left, &right| {
        detailed[left]
            .conformer
            .energy
            .total_cmp(&detailed[right].conformer.energy)
    });
    retry_indices.truncate(retry_candidates);

    #[cfg(not(all(target_arch = "wasm32", target_os = "unknown")))]
    let retries: Vec<_> = retry_indices
        .par_iter()
        .map(|&index| {
            (
                index,
                optimize_mmff_conformer(
                    &field,
                    detailed[index].conformer.coords.clone(),
                    retry_max_iters,
                ),
            )
        })
        .collect();
    #[cfg(all(target_arch = "wasm32", target_os = "unknown"))]
    let retries: Vec<_> = retry_indices
        .iter()
        .map(|&index| {
            (
                index,
                optimize_mmff_conformer(
                    &field,
                    detailed[index].conformer.coords.clone(),
                    retry_max_iters,
                ),
            )
        })
        .collect();

    for (index, retry) in retries {
        if retry.energy.is_finite()
            && retry.energy <= detailed[index].conformer.energy
            && stereo_safe_retry(mh, &retry.coords)
        {
            detailed[index].conformer = retry;
        }
    }
    Ok(detailed
        .into_iter()
        .map(|result| result.conformer)
        .collect())
}

#[allow(clippy::too_many_arguments)]
pub(super) fn rdkit_embed_multiple_confs_mmff_retry_policy(
    mh: &Molecule,
    num_confs: usize,
    o: &RdkitEmbedOptions,
    initial_max_iters: u32,
    retry_max_iters: u32,
    retry_candidates: usize,
    retry_only_when_none_converged: bool,
) -> Result<Vec<RdkitMmffConformer>, RdkitEmbedMmffError> {
    checked_fallback::reject_enhanced_stereo(mh)?;
    let conformers = rdkit_embed_multiple_confs(mh, num_confs, o)?;
    let Some(first) = conformers.first() else {
        return Ok(Vec::new());
    };
    let field = chematic_ff::rdkit_mmff::RdkitMmffField::new(mh, first, 100.0, true)
        .map_err(|error| RdkitEmbedMmffError::ForceField(error.to_string()))?;
    let mut optimized = optimize_mmff_conformers(&field, conformers, initial_max_iters);

    if retry_candidates == 0
        || retry_max_iters == 0
        || (retry_only_when_none_converged
            && optimized.iter().any(|conformer| conformer.status == 0))
    {
        return Ok(optimized);
    }
    let mut retry_indices: Vec<usize> = optimized
        .iter()
        .enumerate()
        .filter_map(|(index, conformer)| {
            (conformer.status != 0 && conformer.energy.is_finite()).then_some(index)
        })
        .collect();
    // Stable sort over ascending indices: equal energies keep index order.
    retry_indices
        .sort_by(|&left, &right| optimized[left].energy.total_cmp(&optimized[right].energy));
    retry_indices.truncate(retry_candidates);

    #[cfg(not(all(target_arch = "wasm32", target_os = "unknown")))]
    let retries: Vec<_> = retry_indices
        .par_iter()
        .map(|&index| {
            (
                index,
                optimize_mmff_conformer(&field, optimized[index].coords.clone(), retry_max_iters),
            )
        })
        .collect();
    #[cfg(all(target_arch = "wasm32", target_os = "unknown"))]
    let retries: Vec<_> = retry_indices
        .iter()
        .map(|&index| {
            (
                index,
                optimize_mmff_conformer(&field, optimized[index].coords.clone(), retry_max_iters),
            )
        })
        .collect();

    for (index, retry) in retries {
        if retry.energy.is_finite()
            && retry.energy <= optimized[index].energy
            && stereo_safe_retry(mh, &retry.coords)
        {
            optimized[index] = retry;
        }
    }
    Ok(optimized)
}
