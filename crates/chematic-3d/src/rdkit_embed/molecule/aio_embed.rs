//! Seeded experimental ETKDGv4 all-in-one embedding.
use super::aio_acceptance::{AioRejection, AioValidation};
use super::aio_prepared::{AioPrepared, convert};
use super::*;
use crate::rdkit_embed::aio_base_field::AioGradientMode;
use crate::rdkit_embed::dg::{
    SymmMatrix, compute_initial_coords, pick_random_dist_mat, pick_random_dist_mat_fused,
};
use crate::rdkit_embed::rng::MinstdRand;

/// Outcome of one attempted initial embedding and minimization.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AioEmbedAttempt {
    InitialCoordinates,
    Rejected(AioRejection),
    Accepted,
}

/// Coordinates and per-attempt outcomes for one requested conformer.
#[derive(Clone, Debug)]
pub struct AioEmbedding {
    /// `None` when the attempt limit was exhausted without an accepted result.
    pub coordinates: Option<Vec<[f64; 3]>>,
    pub attempts: Vec<AioEmbedAttempt>,
}

/// Seeded, single-fragment experimental ETKDGv4 all-in-one embedding.
///
/// Samples a new distance matrix on each attempt, retains all four initial
/// dimensions when chirality requires them, minimizes the prepared field and
/// applies the checked acceptance gates. Uses the existing seeded RDKit-style
/// random stream. Coordinate maps, internal constraints, disconnected
/// fragments and multi-conformer generation are not supported by this entry
/// point. Numerical compatibility and conformer quality are not guaranteed.
pub fn etkdg_v4_aio_embed_molecule(
    molecule: &Molecule,
    options: &RdkitEmbedOptions,
    gradient_mode: AioGradientMode,
) -> Result<AioEmbedding, RdkitEmbedError> {
    embed_molecule(molecule, options, gradient_mode, false)
}

/// Experimental variant using fused distance interpolation. On the pinned
/// macOS arm64 RDKit wheel this matches the wheel's interpolation rounding.
/// Other platforms are unverified, and conformers can change substantially.
pub fn etkdg_v4_aio_embed_molecule_fused_distances(
    molecule: &Molecule,
    options: &RdkitEmbedOptions,
    gradient_mode: AioGradientMode,
) -> Result<AioEmbedding, RdkitEmbedError> {
    embed_molecule(molecule, options, gradient_mode, true)
}

fn embed_molecule(
    molecule: &Molecule,
    options: &RdkitEmbedOptions,
    gradient_mode: AioGradientMode,
    fused_distances: bool,
) -> Result<AioEmbedding, RdkitEmbedError> {
    let mut params = options.clone();
    params.et_version = 4;
    validate_options(molecule, &params)?;
    let fragments = prepare_fragments(molecule, &params)?;
    if fragments.len() != 1 {
        return Err(RdkitEmbedError::Unsupported(
            "all-in-one embedding currently requires one fragment".into(),
        ));
    }
    let fragment = &fragments[0];
    let prepared = AioPrepared::new(molecule, fragment, &params)?;
    embed_prepared(
        molecule,
        &params,
        gradient_mode,
        fused_distances,
        fragment,
        &prepared,
    )
}

/// Generate independent all-in-one embeddings for explicit seeds in input
/// order. Preparation is shared, but every seed uses its own random stream.
/// Exhausted attempts are returned as `coordinates: None` at the corresponding
/// index, rather than omitted. Duplicate seeds repeat the same calculation.
/// `options.random_seed` is ignored; all supplied seeds must be nonnegative.
/// This does not rank or deduplicate conformers, minimize MMFF energy, or
/// reproduce RDKit's multi-conformer seed schedule.
pub fn etkdg_v4_aio_embed_seeds(
    molecule: &Molecule,
    seeds: &[i32],
    options: &RdkitEmbedOptions,
    gradient_mode: AioGradientMode,
    fused_distances: bool,
) -> Result<Vec<AioEmbedding>, RdkitEmbedError> {
    let mut params = options.clone();
    params.et_version = 4;
    params.random_seed = 0;
    validate_options(molecule, &params)?;
    if seeds.iter().any(|seed| *seed < 0) {
        return Err(RdkitEmbedError::Unsupported(
            "all seeds must be nonnegative".into(),
        ));
    }
    if seeds.is_empty() {
        return Ok(Vec::new());
    }
    let fragments = prepare_fragments(molecule, &params)?;
    if fragments.len() != 1 {
        return Err(RdkitEmbedError::Unsupported(
            "all-in-one embedding currently requires one fragment".into(),
        ));
    }
    let fragment = &fragments[0];
    let prepared = AioPrepared::new(molecule, fragment, &params)?;
    let mut results = Vec::with_capacity(seeds.len());
    for &seed in seeds {
        params.random_seed = seed;
        results.push(embed_prepared(
            molecule,
            &params,
            gradient_mode,
            fused_distances,
            fragment,
            &prepared,
        )?);
    }
    Ok(results)
}

fn embed_prepared(
    molecule: &Molecule,
    params: &RdkitEmbedOptions,
    gradient_mode: AioGradientMode,
    fused_distances: bool,
    fragment: &PreparedFragment,
    prepared: &AioPrepared,
) -> Result<AioEmbedding, RdkitEmbedError> {
    let field = prepared.field(gradient_mode);
    let n = molecule.atom_count();
    let dim = prepared.dimension;
    let max = if params.max_iterations == 0 {
        u32::try_from(n)
            .ok()
            .and_then(|n| n.checked_mul(10))
            .ok_or_else(|| RdkitEmbedError::Unsupported("too many atoms".into()))?
    } else {
        params.max_iterations
    };
    let mut rng = MinstdRand::new(params.random_seed as u32);
    let mut distances = SymmMatrix::new(n);
    let mut position = vec![0.0; n * dim];
    let mut attempts = Vec::new();
    for _ in 0..max {
        if fused_distances {
            pick_random_dist_mat_fused(&fragment.bounds, &mut distances, &mut rng);
        } else {
            pick_random_dist_mat(&fragment.bounds, &mut distances, &mut rng);
        }
        let initial = compute_initial_coords(&distances, &mut position, dim, &mut rng, true, 1)
            .map_err(|_| {
                RdkitEmbedError::Unsupported("initial coordinate calculation failed".into())
            })?;
        if !initial {
            attempts.push(AioEmbedAttempt::InitialCoordinates);
            continue;
        }
        let optimized = field
            .minimize_staged(&mut position, 1e-3, prepared.heavy)
            .map_err(convert)?;
        let verdict = if !optimized.accepted_energy {
            AioValidation::Rejected(AioRejection::Energy)
        } else {
            super::aio_acceptance::validate(&position, dim, fragment, params, &prepared.details)
        };
        match verdict {
            AioValidation::Accepted => {
                attempts.push(AioEmbedAttempt::Accepted);
                let coordinates = position
                    .chunks_exact(dim)
                    .map(|p| [p[0], p[1], p[2]])
                    .collect();
                return Ok(AioEmbedding {
                    coordinates: Some(coordinates),
                    attempts,
                });
            }
            AioValidation::Rejected(reason) => attempts.push(AioEmbedAttempt::Rejected(reason)),
        }
    }
    Ok(AioEmbedding {
        coordinates: None,
        attempts,
    })
}

#[cfg(test)]
#[path = "aio_embed/tests.rs"]
mod tests;
