//! Quality-oriented ETKDG/MMFF94 searches: best-gradient batches and torsion pools.

use super::*;

/// Quality-oriented ETKDG/MMFF94 profile: optimize both the RDKit-compatible
/// and exact sixth-order-gradient ensembles when the molecule has a fifth- or
/// sixth-order torsion coefficient. Otherwise, the search uses subsequent seed
/// batches instead of comparing both evaluation orders for the same seeds.
/// This is a search heuristic: the two orders can differ by rounding even
/// without fifth- or sixth-order terms. Keep the lowest finite-energy candidate
/// across the ensembles, then fill the remaining slots with converged candidates before
/// unfinished ones, ordered by energy. At most `num_confs` conformers are
/// returned. Energies are evaluated at returned coordinates with the prepared
/// field, adding an energy evaluation per optimized candidate. The lowest
/// finite-energy unfinished candidate gets an additional MMFF pass of at most
/// twice `max_iters` steps after the first two ensembles, and again after the
/// third and optional fourth seed batches. Only a converged, non-higher-energy
/// and stereo-safe retry is retained. The initial candidates are not checked
/// for stereo after MMFF minimization; use a checked ensemble API when every
/// returned geometry must preserve declared stereo.
/// The profile spends roughly twice the embedding and MMFF work of the
/// compatibility API when comparing both evaluation orders. Otherwise it runs
/// three seed batches and a fourth only when the third improves the best energy by
/// more than 0.01 kcal/mol. Up to three optional MMFF retries follow.
/// Enhanced stereo groups are rejected; the initial ensemble is not a
/// complete stereo-checked report.
pub fn etkdg_embed_multiple_confs_mmff_best_gradient(
    mh: &Molecule,
    num_confs: usize,
    o: &RdkitEmbedOptions,
    max_iters: u32,
) -> Result<Vec<RdkitMmffConformer>, RdkitEmbedMmffError> {
    etkdg_embed_multiple_confs_mmff_best_gradient_impl(mh, num_confs, o, max_iters, 0.0, None)
}

pub(super) fn etkdg_embed_multiple_confs_mmff_best_gradient_impl(
    mh: &Molecule,
    num_confs: usize,
    o: &RdkitEmbedOptions,
    max_iters: u32,
    diversity_rmsd: f64,
    gradient_limit: Option<f64>,
) -> Result<Vec<RdkitMmffConformer>, RdkitEmbedMmffError> {
    checked_fallback::reject_enhanced_stereo(mh)?;
    validate_options(mh, o)?;
    if num_confs == 0 {
        return Ok(Vec::new());
    }
    let prepared = match prepare_fragments(mh, o) {
        Ok(prepared) => prepared,
        Err(RdkitEmbedError::Failed) => return Ok(Vec::new()),
        Err(error) => return Err(error.into()),
    };
    let check = |mut candidates: Vec<RdkitMmffConformer>| {
        if let Some(limit) = gradient_limit {
            check_quality_gradients(mh, &mut candidates, limit);
        }
        candidates
    };
    let compatibility = embed_prepared_multiple_confs(&prepared, num_confs, 0, o, false)?;
    let compatibility = check(optimize_mmff_molecule(mh, compatibility, max_iters)?);
    let compare_gradient_orders = has_fifth_or_sixth_order_torsion(&prepared);
    if !compare_gradient_orders
        && num_confs
            .checked_mul(2)
            .and_then(|count| conformer_seed(o.random_seed, count - 1).ok())
            .is_none()
    {
        return Ok(check(refine_unfinished_quality_minimum(
            mh,
            compatibility,
            max_iters,
        )));
    }
    let alternative = embed_prepared_multiple_confs(
        &prepared,
        num_confs,
        if compare_gradient_orders {
            0
        } else {
            num_confs
        },
        o,
        compare_gradient_orders,
    )
    .map_err(RdkitEmbedMmffError::from)
    .and_then(|coords| optimize_mmff_molecule(mh, coords, max_iters));
    let alternative = match alternative {
        Ok(conformers) => check(conformers),
        Err(_) if !compare_gradient_orders => {
            return Ok(check(refine_unfinished_quality_minimum(
                mh,
                compatibility,
                max_iters,
            )));
        }
        Err(error) => return Err(error),
    };
    let selected = check(refine_unfinished_quality_minimum(
        mh,
        select_quality_candidates_with_diversity(
            mh,
            compatibility,
            alternative,
            num_confs,
            diversity_rmsd,
        ),
        max_iters,
    ));
    if compare_gradient_orders
        || num_confs
            .checked_mul(3)
            .and_then(|count| conformer_seed(o.random_seed, count - 1).ok())
            .is_none()
    {
        return Ok(selected);
    }
    later_quality_batches(
        mh,
        &prepared,
        selected,
        num_confs,
        o,
        max_iters,
        diversity_rmsd,
        &check,
    )
}

/// Run the third seed batch and, when it lowers the best energy by more than
/// 0.01 kcal/mol, a fourth. A failed batch keeps the current selection.
#[allow(clippy::too_many_arguments)]
fn later_quality_batches(
    mh: &Molecule,
    prepared: &[PreparedFragment],
    selected: Vec<RdkitMmffConformer>,
    num_confs: usize,
    o: &RdkitEmbedOptions,
    max_iters: u32,
    diversity_rmsd: f64,
    check: &dyn Fn(Vec<RdkitMmffConformer>) -> Vec<RdkitMmffConformer>,
) -> Result<Vec<RdkitMmffConformer>, RdkitEmbedMmffError> {
    let before_third = lowest_finite_energy(&selected);
    let third = embed_prepared_multiple_confs(prepared, num_confs, num_confs * 2, o, false)
        .map_err(RdkitEmbedMmffError::from)
        .and_then(|coords| optimize_mmff_molecule(mh, coords, max_iters));
    match third {
        Ok(third) => {
            let third = check(third);
            let selected = check(refine_unfinished_quality_minimum(
                mh,
                select_quality_candidates_with_diversity(
                    mh,
                    selected,
                    third,
                    num_confs,
                    diversity_rmsd,
                ),
                max_iters,
            ));
            let improved = before_third
                .zip(lowest_finite_energy(&selected))
                .is_some_and(|(before, after)| after < before - 0.01);
            let fourth_seed_fits = num_confs
                .checked_mul(4)
                .and_then(|count| i32::try_from(count).ok())
                .and_then(|count| o.random_seed.checked_mul(count))
                .is_some();
            if !improved || !fourth_seed_fits {
                return Ok(selected);
            }
            let fourth =
                embed_prepared_multiple_confs(prepared, num_confs, num_confs * 3, o, false)
                    .map_err(RdkitEmbedMmffError::from)
                    .and_then(|coords| optimize_mmff_molecule(mh, coords, max_iters));
            match fourth {
                Ok(fourth) => Ok(check(refine_unfinished_quality_minimum(
                    mh,
                    select_quality_candidates_with_diversity(
                        mh,
                        selected,
                        check(fourth),
                        num_confs,
                        diversity_rmsd,
                    ),
                    max_iters,
                ))),
                Err(_) => Ok(selected),
            }
        }
        Err(_) => Ok(selected),
    }
}

/// Run the quality profile and continue up to `retry_candidates` unfinished
/// conformers, chosen by increasing finite energy. Each gets at most
/// `retry_iters` more MMFF94 iterations. Keep a retry only when its actual
/// energy does not increase, it has a non-error status, and its declared
/// stereo is evaluable and satisfied. Output order is unchanged, so the lowest
/// energy may no longer be first. An improved but still unfinished result
/// retains status 1. Unchanged initial conformers are not stereo-checked here.
/// Zero retry budget or count returns exactly the original quality profile.
pub fn etkdg_embed_multiple_confs_mmff_best_gradient_with_retry(
    mh: &Molecule,
    num_confs: usize,
    o: &RdkitEmbedOptions,
    max_iters: u32,
    retry_iters: u32,
    retry_candidates: usize,
) -> Result<Vec<RdkitMmffConformer>, RdkitEmbedMmffError> {
    let candidates = etkdg_embed_multiple_confs_mmff_best_gradient(mh, num_confs, o, max_iters)?;
    Ok(refine_unfinished_quality_candidates(
        mh,
        candidates,
        retry_iters,
        retry_candidates,
    ))
}

/// Quality search with an optional fixed-index heavy-atom diversity preference.
/// During candidate selection, prefer geometries at least `diversity_rmsd`
/// angstrom apart after rigid alignment, then fill remaining slots with close
/// candidates. The lowest finite-energy candidate is retained first. This is
/// greedy, does not account for atom symmetry, and retry minimization can bring
/// selected candidates close together again. A zero threshold preserves the
/// legacy search. Negative and nonfinite thresholds are rejected.
///
/// The retry budget has the same acceptance and output-order semantics as
/// [`etkdg_embed_multiple_confs_mmff_best_gradient_with_retry`].
pub fn etkdg_embed_multiple_confs_mmff_best_gradient_diverse_with_retry(
    mh: &Molecule,
    num_confs: usize,
    o: &RdkitEmbedOptions,
    max_iters: u32,
    retry_iters: u32,
    retry_candidates: usize,
    diversity_rmsd: f64,
) -> Result<Vec<RdkitMmffConformer>, RdkitEmbedMmffError> {
    if !diversity_rmsd.is_finite() || diversity_rmsd < 0.0 {
        return Err(RdkitEmbedError::Unsupported(
            "diversity_rmsd must be finite and nonnegative".into(),
        )
        .into());
    }
    let candidates = etkdg_embed_multiple_confs_mmff_best_gradient_impl(
        mh,
        num_confs,
        o,
        max_iters,
        diversity_rmsd,
        None,
    )?;
    Ok(refine_unfinished_quality_candidates(
        mh,
        candidates,
        retry_iters,
        retry_candidates,
    ))
}

/// Quality search with fixed-index diversity, bounded retries and a fresh
/// MMFF gradient check before and after retries. A status-0 result is demoted
/// to status 1 when any gradient component exceeds `max_gradient` kcal/mol/Å,
/// when coordinates or energy are invalid, or when a fresh field cannot be
/// constructed. This check uses the actual returned coordinates and is not a
/// guarantee of valid geometry, preserved stereo or a global minimum.
/// Demoted candidates can use the normal retry budget. Each optimized batch
/// and intermediate retry is checked before subsequent selection. The selector
/// still retains the lowest finite-energy candidate even when unfinished.
/// A nonfinite or negative threshold is rejected.
#[allow(clippy::too_many_arguments)]
pub fn etkdg_embed_multiple_confs_mmff_best_gradient_checked_with_retry(
    mh: &Molecule,
    num_confs: usize,
    o: &RdkitEmbedOptions,
    max_iters: u32,
    retry_iters: u32,
    retry_candidates: usize,
    diversity_rmsd: f64,
    max_gradient: f64,
) -> Result<Vec<RdkitMmffConformer>, RdkitEmbedMmffError> {
    if !diversity_rmsd.is_finite()
        || diversity_rmsd < 0.0
        || !max_gradient.is_finite()
        || max_gradient < 0.0
    {
        return Err(RdkitEmbedError::Unsupported(
            "diversity_rmsd and max_gradient must be finite and nonnegative".into(),
        )
        .into());
    }
    let mut candidates = etkdg_embed_multiple_confs_mmff_best_gradient_impl(
        mh,
        num_confs,
        o,
        max_iters,
        diversity_rmsd,
        Some(max_gradient),
    )?;
    check_quality_gradients(mh, &mut candidates, max_gradient);
    let mut candidates =
        refine_unfinished_quality_candidates(mh, candidates, retry_iters, retry_candidates);
    check_quality_gradients(mh, &mut candidates, max_gradient);
    Ok(candidates)
}

/// Accuracy-oriented follow-up to the quality profile. For the lowest
/// converged MMFF94 conformer, rotate each of at most twelve strict,
/// acyclic rotatable bonds by ±120 degrees and minimize the resulting
/// coordinates for at most `max_iters` steps. If the first pass improves the
/// minimum, repeat once from the improved geometry so that two torsion moves
/// can be combined. Only a finite, converged, lower-energy and stereo-safe
/// result may replace an ensemble member. This adds up to 48 MMFF
/// minimizations and leaves the compatibility and existing quality profiles
/// unchanged.
/// Enhanced stereo groups are rejected; initial ensemble members are not
/// certified by the retry's stereo check.
pub fn etkdg_embed_multiple_confs_mmff_torsion_search(
    mh: &Molecule,
    num_confs: usize,
    o: &RdkitEmbedOptions,
    max_iters: u32,
) -> Result<Vec<RdkitMmffConformer>, RdkitEmbedMmffError> {
    torsion_search_with_gradient_limit(mh, num_confs, o, max_iters, None)
}

pub(super) fn torsion_search_with_gradient_limit(
    mh: &Molecule,
    num_confs: usize,
    o: &RdkitEmbedOptions,
    max_iters: u32,
    gradient_limit: Option<f64>,
) -> Result<Vec<RdkitMmffConformer>, RdkitEmbedMmffError> {
    let candidates = if let Some(limit) = gradient_limit {
        etkdg_embed_multiple_confs_mmff_best_gradient_checked_with_retry(
            mh, num_confs, o, max_iters, 0, 0, 0.0, limit,
        )?
    } else {
        etkdg_embed_multiple_confs_mmff_best_gradient(mh, num_confs, o, max_iters)?
    };
    Ok(refine_best_with_torsion_moves(
        mh,
        candidates,
        max_iters,
        gradient_limit,
    ))
}

/// Search a larger ETKDG/MMFF94 candidate pool while returning at most
/// `num_confs` conformers. The candidate count controls the seed batches in
/// the quality profile; the returned ensemble is ranked by finite energy and
/// convergence. This is an explicit accuracy-versus-work choice: increasing
/// `candidate_confs` can lower the minimum but costs more embedding and MMFF
/// optimizations. A larger pool also runs the original-size search and retains
/// its minimum, omitting exact duplicates. Equal counts use one search.
pub fn etkdg_embed_multiple_confs_mmff_torsion_search_with_pool(
    mh: &Molecule,
    num_confs: usize,
    candidate_confs: usize,
    o: &RdkitEmbedOptions,
    max_iters: u32,
) -> Result<Vec<RdkitMmffConformer>, RdkitEmbedMmffError> {
    torsion_search_pool_impl(mh, num_confs, candidate_confs, o, max_iters, None)
}

/// Torsion search with a fresh maximum-component MMFF gradient check in
/// each quality batch and each candidate torsion move. An apparent status-0
/// minimum is demoted to status 1 when its gradient exceeds `max_gradient` or
/// cannot be evaluated; a demoted torsion move is not accepted. The lowest
/// finite-energy candidate may still be returned unfinished. This is not a
/// guarantee of valid geometry, stereo, or a global minimum. Enhanced stereo
/// groups are rejected because their semantics are not checked.
pub fn etkdg_embed_multiple_confs_mmff_torsion_search_with_pool_checked(
    mh: &Molecule,
    num_confs: usize,
    candidate_confs: usize,
    o: &RdkitEmbedOptions,
    max_iters: u32,
    max_gradient: f64,
) -> Result<Vec<RdkitMmffConformer>, RdkitEmbedMmffError> {
    if !max_gradient.is_finite() || max_gradient < 0.0 {
        return Err(RdkitEmbedError::Unsupported(
            "max_gradient must be finite and nonnegative".into(),
        )
        .into());
    }
    if !mh.stereo_groups().is_empty() {
        return Err(RdkitEmbedError::Unsupported(
            "checked torsion search does not verify enhanced stereo groups".into(),
        )
        .into());
    }
    torsion_search_pool_impl(
        mh,
        num_confs,
        candidate_confs,
        o,
        max_iters,
        Some(max_gradient),
    )
}

pub(super) fn torsion_search_pool_impl(
    mh: &Molecule,
    num_confs: usize,
    candidate_confs: usize,
    o: &RdkitEmbedOptions,
    max_iters: u32,
    gradient_limit: Option<f64>,
) -> Result<Vec<RdkitMmffConformer>, RdkitEmbedMmffError> {
    checked_fallback::reject_enhanced_stereo(mh)?;
    if candidate_confs < num_confs {
        return Err(RdkitEmbedError::Unsupported(
            "candidate_confs must be at least num_confs".into(),
        )
        .into());
    }
    if num_confs == 0 {
        return Ok(Vec::new());
    }
    let baseline = torsion_search_with_gradient_limit(mh, num_confs, o, max_iters, gradient_limit)?;
    if candidate_confs == num_confs {
        return Ok(baseline);
    }
    let expanded =
        torsion_search_with_gradient_limit(mh, candidate_confs, o, max_iters, gradient_limit)?;
    let expanded = omit_identical_pool_candidates(&baseline, expanded);
    Ok(select_quality_candidates(baseline, expanded, num_confs))
}

pub(super) fn lowest_finite_energy(candidates: &[RdkitMmffConformer]) -> Option<f64> {
    candidates
        .iter()
        .map(|candidate| candidate.energy)
        .filter(|energy| energy.is_finite())
        .min_by(f64::total_cmp)
}

pub(super) fn select_quality_candidates(
    compatibility: Vec<RdkitMmffConformer>,
    alternative: Vec<RdkitMmffConformer>,
    limit: usize,
) -> Vec<RdkitMmffConformer> {
    if limit == 0 {
        return Vec::new();
    }
    let mut candidates = compatibility;
    candidates.extend(alternative);
    let Some(best_index) = candidates
        .iter()
        .enumerate()
        .filter(|(_, candidate)| candidate.energy.is_finite())
        .min_by(|(_, left), (_, right)| left.energy.total_cmp(&right.energy))
        .map(|(index, _)| index)
    else {
        candidates.truncate(limit);
        return candidates;
    };
    let best = candidates.remove(best_index);
    // Stable sorting keeps seed order for exact ties. A candidate stopped at
    // the iteration limit may be useful, but a converged geometry is a more
    // reliable member of the returned ensemble.
    candidates.sort_by(|left, right| {
        (!left.energy.is_finite())
            .cmp(&!right.energy.is_finite())
            .then_with(|| (left.status != 0).cmp(&(right.status != 0)))
            .then_with(|| left.energy.total_cmp(&right.energy))
    });
    let mut selected = Vec::with_capacity(limit.min(candidates.len() + 1));
    selected.push(best);
    selected.extend(candidates.into_iter().take(limit.saturating_sub(1)));
    selected
}

// The existing energy ranking supplies deterministic priority. Diversity is
// greedy and uses fixed-index heavy atoms; duplicates fill any remaining slots.
pub(super) fn select_quality_candidates_with_diversity(
    mol: &Molecule,
    first: Vec<RdkitMmffConformer>,
    second: Vec<RdkitMmffConformer>,
    limit: usize,
    threshold: f64,
) -> Vec<RdkitMmffConformer> {
    if threshold == 0.0 || limit == 0 {
        return select_quality_candidates(first, second, limit);
    }
    let all = first.len().saturating_add(second.len());
    let ranked = select_quality_candidates(first, second, all);
    let indices: Vec<_> = mol
        .atoms()
        .filter_map(|(i, a)| (a.element.atomic_number() > 1).then_some(i.0 as usize))
        .collect();
    if indices.len() < 2 {
        return ranked.into_iter().take(limit).collect();
    }
    let mut selected: Vec<RdkitMmffConformer> = Vec::new();
    let mut refs: Vec<Vec<[f64; 3]>> = Vec::new();
    let mut deferred = Vec::new();
    for candidate in ranked {
        if selected.len() >= limit {
            break;
        }
        let valid = candidate.coords.len() == mol.atom_count()
            && candidate.coords.iter().flatten().all(|x| x.is_finite());
        let coords = valid.then(|| {
            indices
                .iter()
                .map(|&i| candidate.coords[i])
                .collect::<Vec<_>>()
        });
        let duplicate = coords.as_ref().is_some_and(|coords| {
            refs.iter().any(|reference| {
                let rmsd = crate::align::align_coords(reference, coords).rmsd;
                rmsd.is_finite() && rmsd < threshold
            })
        });
        if duplicate && !selected.is_empty() {
            deferred.push(candidate);
        } else {
            if let Some(coords) = coords {
                refs.push(coords);
            }
            selected.push(candidate);
        }
    }
    let remaining = limit.saturating_sub(selected.len());
    selected.extend(deferred.into_iter().take(remaining));
    selected
}
