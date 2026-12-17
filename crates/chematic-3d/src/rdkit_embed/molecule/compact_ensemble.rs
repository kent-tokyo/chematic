//! Compact conformer ensembles: many candidates in, a few distinct
//! low-energy conformers out.
//!
//! Embedding is [`rdkit_embed_multiple_confs`] (an RDKit ETKDGv3-compatible
//! procedure). Identical seeds do not guarantee identical coordinates across
//! implementations or platforms. Every candidate is minimized with
//! RDKit-compatible MMFF94, or UFF when MMFF94 cannot type the molecule.
//! Candidates are then visited by
//! increasing energy (converged ones first) and one is kept only when its
//! symmetry-aware heavy-atom RMSD to every kept conformer is at least the
//! threshold, the same test as RDKit's `pruneRmsThresh`
//! ([`crate::rdkit_prune_conformers_by_rms`]).
//!
//! In a comparison on recently released PDB ligands (298 chemical components
//! first released on or after 2026-06-01; an exposure screen later found two
//! of their graphs in earlier development sets), 50 candidates reduced to 10
//! at 1.0 Å put a conformer within 1 Å of the crystal pose in the returned
//! set for 201 ligands, against 182 for the first 10 conformers of RDKit
//! 2026.09.3's `EmbedMultipleConfs`, 186 for RDKit pruning at 1.0 Å while
//! embedding and keeping the 10 lowest energies, and 161 for its 10
//! lowest-energy conformers (`benchmarks/2026-12-06-3d-pdb-recent`). The
//! threshold was chosen on a separate development set. A low MMFF energy is not a promise of an
//! experimental pose; the set is meant for downstream scoring.

use super::*;
#[cfg(test)]
use crate::conformer_prune::rdkit_prune_conformers_by_rms;
use crate::conformer_prune::{
    boltzmann_basin_pick, prune_with_fill, prune_with_limit, representative_of,
};

/// Settings for [`compact_conformer_ensemble`].
#[derive(Clone, Debug)]
pub struct CompactEnsembleOptions {
    /// ETKDG candidates to embed and minimize (RDKit `numConfs`).
    pub candidates: usize,
    /// Upper bound on the returned conformers.
    pub max_conformers: usize,
    /// Minimum heavy-atom RMSD (Å) between returned conformers; zero keeps
    /// near duplicates.
    pub rms_threshold: f64,
    /// Force-field iterations per candidate.
    pub max_iters: u32,
    /// Drop candidates more than this many kcal/mol above the lowest
    /// converged energy. `None` keeps every energy.
    pub energy_window: Option<f64>,
}

impl Default for CompactEnsembleOptions {
    fn default() -> Self {
        Self {
            candidates: 50,
            max_conformers: 10,
            rms_threshold: 1.0,
            max_iters: 500,
            energy_window: None,
        }
    }
}

/// Electrostatics used when MMFF94 minimizes and ranks compact candidates.
/// UFF fallbacks ignore it.
///
/// RDKit's default is `Constant(1.0)`. `Distance(4.0)` (RDKit
/// `SetMMFFDielectricModel(DISTANCE)`, ε = 4r) damps intramolecular
/// electrostatics, so candidates collapse less onto internal hydrogen bonds and
/// salt bridges that a binding site or solvent would break. On two development
/// sets of 298 recently released PDB ligands, the first conformer was within
/// 1 Å of the crystal pose for 90 and 96 ligands instead of 87 and 87, and the
/// first ten for 212 and 215 instead of 201 and 204
/// (`benchmarks/2026-12-09-3d-pose-dielectric`).
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum CompactDielectric {
    /// Constant relative dielectric ε (Coulomb term over ε·r).
    Constant(f64),
    /// Distance-dependent dielectric ε·r (Coulomb term over ε·r²).
    Distance(f64),
}

impl Default for CompactDielectric {
    fn default() -> Self {
        Self::Constant(1.0)
    }
}

/// How the first conformer of a compact ensemble is chosen. The rest follow
/// in energy order with the usual RMS pruning.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
#[non_exhaustive]
pub enum CompactFirst {
    /// The lowest-energy candidate (converged ones first).
    #[default]
    LowestEnergy,
    /// The conformer standing for the candidate with the largest
    /// Boltzmann-weighted neighbourhood: `Σ exp(-(E_j - E_min) / kt)` over
    /// candidates within `radius` Å symmetry-aware heavy-atom RMSD. The
    /// energy-first pruned set is kept and only reordered: the pick, or the
    /// kept conformer that pruned it, moves to the front. A single lowest
    /// minimum is a weak guess at an experimental pose; a broad, low basin is
    /// a better one. `kt` is in kcal/mol.
    Basin { kt: f64, radius: f64 },
}

impl CompactFirst {
    /// `Basin { kt: 1.0, radius: 1.0 }`, the setting chosen on the
    /// development sets of `benchmarks/2026-12-09-3d-top1-basin`.
    pub const BASIN: Self = Self::Basin {
        kt: 1.0,
        radius: 1.0,
    };
}

/// Force field used to minimize a compact ensemble.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum CompactEnsembleForceField {
    /// No candidate embedded, so no force field was prepared or used.
    NotEvaluated,
    Mmff94,
    /// MMFF94 could not type the molecule (for example B or Se).
    Uff,
}

impl CompactEnsembleForceField {
    /// `"NOT_EVALUATED"`, `"MMFF94"` or `"UFF"`.
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::NotEvaluated => "NOT_EVALUATED",
            Self::Mmff94 => "MMFF94",
            Self::Uff => "UFF",
        }
    }
}

/// One conformer of a [`CompactEnsemble`].
#[derive(Clone, Debug)]
pub struct CompactConformer {
    /// Coordinates for every atom of the input molecule.
    pub coords: Vec<[f64; 3]>,
    /// Energy at `coords`, kcal/mol, in the ensemble's force field.
    pub energy: f64,
    /// Whether the minimizer converged within the iteration budget.
    pub converged: bool,
    /// Position among the embedded candidates (seed order).
    pub candidate_index: usize,
}

/// Result of [`compact_conformer_ensemble`].
#[derive(Clone, Debug)]
pub struct CompactEnsemble {
    /// In the ordinary compact result, converged conformers by energy, then
    /// unconverged by energy. Filled results keep that prefix before the
    /// separately ranked supplemental entries.
    pub conformers: Vec<CompactConformer>,
    /// Candidates that embedded successfully.
    pub embedded: usize,
    pub force_field: CompactEnsembleForceField,
}

/// A compact ensemble with the number retained by the primary RMS threshold.
#[derive(Clone, Debug)]
pub struct CompactFilledEnsemble {
    /// Primary results first, followed by supplemental results in rank order.
    pub ensemble: CompactEnsemble,
    /// Length of the primary prefix. Later entries use the fill threshold.
    pub primary_count: usize,
}

fn invalid(message: &str) -> RdkitEmbedMmffError {
    RdkitEmbedError::Unsupported(message.into()).into()
}

/// Minimized coordinates, minimizer status and energy at the coordinates.
type Minimized = (Vec<[f64; 3]>, i32, f64);

fn minimize_all(
    mh: &Molecule,
    embedded: Vec<Vec<[f64; 3]>>,
    max_iters: u32,
    dielectric: CompactDielectric,
) -> Result<(Vec<Minimized>, CompactEnsembleForceField), RdkitEmbedMmffError> {
    let first = embedded[0].clone();
    let mmff_error = match chematic_ff::rdkit_mmff::RdkitMmffField::new(mh, &first, 100.0, true) {
        Ok(mut field) => {
            let (epsilon, distance) = match dielectric {
                CompactDielectric::Constant(e) => (e, false),
                CompactDielectric::Distance(e) => (e, true),
            };
            field
                .set_dielectric_constant(epsilon)
                .map_err(|e| invalid(&e.to_string()))?;
            field.set_distance_dependent_dielectric(distance);
            let optimized = optimize_mmff_conformers(&field, embedded, max_iters)
                .into_iter()
                .map(|c| {
                    let energy = field.energy(c.coords.as_flattened());
                    (c.coords, c.status, energy)
                })
                .collect();
            return Ok((optimized, CompactEnsembleForceField::Mmff94));
        }
        Err(error) => error,
    };
    if !chematic_ff::rdkit_uff::rdkit_uff_has_all_params(mh) {
        return Err(RdkitEmbedMmffError::ForceField(format!(
            "MMFF94 unavailable ({mmff_error}); UFF is missing parameters for one or more atoms"
        )));
    }
    let run = |coords: Vec<[f64; 3]>| {
        // UFF parameterization can depend on the initial geometry (including
        // five-coordinate angle assignment and nonbonded cutoffs).
        let field = chematic_ff::rdkit_uff::RdkitUffField::new(mh, &coords, 10.0, true);
        let mut pos = coords.as_flattened().to_vec();
        let (status, _) = field.optimize(&mut pos, max_iters);
        let energy = field.energy(&pos);
        let coords = pos.chunks(3).map(|c| [c[0], c[1], c[2]]).collect();
        (coords, status, energy)
    };
    #[cfg(not(all(target_arch = "wasm32", target_os = "unknown")))]
    let optimized = embedded.into_par_iter().map(run).collect();
    #[cfg(all(target_arch = "wasm32", target_os = "unknown"))]
    let optimized = embedded.into_iter().map(run).collect();
    Ok((optimized, CompactEnsembleForceField::Uff))
}

/// Embed `options.candidates` RDKit-compatible ETKDGv3 conformers, minimize
/// them, and return at most `options.max_conformers` distinct low-energy ones.
///
/// `mh` must carry explicit hydrogens (from `add_hydrogens`). Candidates
/// with a non-finite energy are dropped; unconverged candidates and
/// line-search failures rank after every converged one.
/// Returns an error when neither force field has parameters for every atom,
/// and an empty ensemble when no candidate embeds.
pub fn compact_conformer_ensemble(
    mh: &Molecule,
    embed: &RdkitEmbedOptions,
    options: &CompactEnsembleOptions,
) -> Result<CompactEnsemble, RdkitEmbedMmffError> {
    compact_inner(
        mh,
        embed,
        options,
        None,
        CompactDielectric::default(),
        CompactFirst::default(),
    )
    .map(|out| out.ensemble)
}

/// [`compact_conformer_ensemble`] with the MMFF94 electrostatics chosen by
/// `dielectric` for both minimization and energy ranking. Reported energies
/// use the same model. `CompactDielectric::Constant(1.0)` gives exactly
/// [`compact_conformer_ensemble`].
pub fn compact_conformer_ensemble_with_dielectric(
    mh: &Molecule,
    embed: &RdkitEmbedOptions,
    options: &CompactEnsembleOptions,
    dielectric: CompactDielectric,
) -> Result<CompactEnsemble, RdkitEmbedMmffError> {
    compact_inner(
        mh,
        embed,
        options,
        None,
        dielectric,
        CompactFirst::default(),
    )
    .map(|out| out.ensemble)
}

/// Named preset for poses close to experimental (crystal) structures: 50
/// ETKDGv3 candidates minimized and ranked with MMFF94's distance-dependent
/// dielectric (ε = 4), reduced to at most 10 conformers at least 1 Å apart.
///
/// Exactly [`compact_conformer_ensemble_with_dielectric`] with
/// [`CompactEnsembleOptions::default`] and `CompactDielectric::Distance(4.0)`;
/// only the random seed is a parameter. It costs one MMFF94
/// minimization per candidate. In the pre-registered PDB holdout v7
/// (`benchmarks/2026-12-16-3d-pdb-holdout-v7`) it placed a conformer within
/// 1 Å of the crystal pose for 39.4% (top 1) and 68.2% (top 10) of 897 cases,
/// against 38.6% and 61.0% for RDKit 2026.09.3's default ETKDGv3 + MMFF94.
/// The defaults of the other functions stay RDKit-compatible.
pub fn pose_accuracy_conformer_ensemble(
    mh: &Molecule,
    random_seed: i32,
) -> Result<CompactEnsemble, RdkitEmbedMmffError> {
    let embed = RdkitEmbedOptions {
        random_seed,
        ..Default::default()
    };
    compact_conformer_ensemble_with_dielectric(
        mh,
        &embed,
        &CompactEnsembleOptions::default(),
        CompactDielectric::Distance(4.0),
    )
}

/// [`compact_conformer_ensemble_with_dielectric`] with the first conformer
/// chosen by `first` (see [`CompactFirst`]). `CompactFirst::LowestEnergy`
/// gives exactly [`compact_conformer_ensemble_with_dielectric`].
pub fn compact_conformer_ensemble_with_selection(
    mh: &Molecule,
    embed: &RdkitEmbedOptions,
    options: &CompactEnsembleOptions,
    dielectric: CompactDielectric,
    first: CompactFirst,
) -> Result<CompactEnsemble, RdkitEmbedMmffError> {
    compact_inner(mh, embed, options, None, dielectric, first).map(|out| out.ensemble)
}

/// Preserve the primary compact ensemble, then fill any remaining slots with
/// additional candidates at a smaller symmetry-aware heavy-atom RMS threshold.
///
/// The primary prefix is exactly what [`compact_conformer_ensemble`] returns
/// with the same inputs; appended candidates have the same energy-window and
/// convergence ordering but need only meet `fill_rms_threshold` against all
/// already accepted candidates. The result can contain fewer than the limit.
/// A threshold of zero allows duplicates. This opt-in policy adds no candidates
/// and does not certify physical quality, stereochemistry, or pose recovery.
pub fn compact_conformer_ensemble_with_fill(
    mh: &Molecule,
    embed: &RdkitEmbedOptions,
    options: &CompactEnsembleOptions,
    fill_rms_threshold: f64,
) -> Result<CompactFilledEnsemble, RdkitEmbedMmffError> {
    check_fill(options, fill_rms_threshold)?;
    compact_inner(
        mh,
        embed,
        options,
        Some(fill_rms_threshold),
        CompactDielectric::default(),
        CompactFirst::default(),
    )
}

/// [`compact_conformer_ensemble_with_fill`] with the MMFF94 electrostatics
/// chosen by `dielectric` (see [`compact_conformer_ensemble_with_dielectric`]).
pub fn compact_conformer_ensemble_with_fill_and_dielectric(
    mh: &Molecule,
    embed: &RdkitEmbedOptions,
    options: &CompactEnsembleOptions,
    fill_rms_threshold: f64,
    dielectric: CompactDielectric,
) -> Result<CompactFilledEnsemble, RdkitEmbedMmffError> {
    check_fill(options, fill_rms_threshold)?;
    compact_inner(
        mh,
        embed,
        options,
        Some(fill_rms_threshold),
        dielectric,
        CompactFirst::default(),
    )
}

fn check_fill(
    options: &CompactEnsembleOptions,
    fill_rms_threshold: f64,
) -> Result<(), RdkitEmbedMmffError> {
    if !fill_rms_threshold.is_finite()
        || fill_rms_threshold < 0.0
        || fill_rms_threshold > options.rms_threshold
    {
        return Err(invalid(
            "fill RMS threshold must be finite and between zero and the primary threshold",
        ));
    }
    Ok(())
}

/// The basin pick only reorders the energy-ranked, pruned set: the conformer
/// that stands for the most populated basin (the pick itself or the kept
/// conformer that pruned it) moves to the front and the others keep their
/// energy order. The returned set is the energy-first one, so top-k for k at
/// or past its old position is unchanged.
fn basin_to_front(
    mh: &Molecule,
    ranked: &[Vec<[f64; 3]>],
    energies: &[f64],
    kept: &mut Vec<usize>,
    primary_count: usize,
    (kt, radius): (f64, f64),
    rms_threshold: f64,
) {
    if ranked.len() < 2 {
        return;
    }
    let Some(pick) = boltzmann_basin_pick(mh, ranked, energies, kt, radius) else {
        return;
    };
    if let Some(pos) = representative_of(mh, ranked, &kept[..primary_count], pick, rms_threshold) {
        let rep = kept.remove(pos);
        kept.insert(0, rep);
    }
}

fn compact_inner(
    mh: &Molecule,
    embed: &RdkitEmbedOptions,
    options: &CompactEnsembleOptions,
    fill_rms_threshold: Option<f64>,
    dielectric: CompactDielectric,
    first: CompactFirst,
) -> Result<CompactFilledEnsemble, RdkitEmbedMmffError> {
    if let CompactFirst::Basin { kt, radius } = first
        && !(kt.is_finite() && kt > 0.0 && radius.is_finite() && radius > 0.0)
    {
        return Err(invalid("basin kt and radius must be finite and positive"));
    }
    if options.candidates == 0 || options.max_conformers == 0 {
        return Err(invalid("candidates and max_conformers must be positive"));
    }
    if !options.rms_threshold.is_finite() || options.rms_threshold < 0.0 {
        return Err(invalid("rms_threshold must be finite and nonnegative"));
    }
    if options
        .energy_window
        .is_some_and(|w| !w.is_finite() || w < 0.0)
    {
        return Err(invalid("energy_window must be finite and nonnegative"));
    }
    let (CompactDielectric::Constant(epsilon) | CompactDielectric::Distance(epsilon)) = dielectric;
    if !epsilon.is_finite() || epsilon <= 0.0 {
        return Err(invalid("dielectric constant must be finite and positive"));
    }
    let embedded = rdkit_embed_multiple_confs(mh, options.candidates, embed)?;
    let count = embedded.len();
    if embedded.is_empty() {
        return Ok(CompactFilledEnsemble {
            ensemble: CompactEnsemble {
                conformers: Vec::new(),
                embedded: 0,
                force_field: CompactEnsembleForceField::NotEvaluated,
            },
            primary_count: 0,
        });
    }
    let (optimized, force_field) = minimize_all(mh, embedded, options.max_iters, dielectric)?;
    let mut order: Vec<usize> = (0..optimized.len())
        .filter(|&i| optimized[i].2.is_finite())
        .collect();
    order.sort_by(|&a, &b| {
        let (sa, sb) = (optimized[a].1 != 0, optimized[b].1 != 0);
        sa.cmp(&sb)
            .then(optimized[a].2.total_cmp(&optimized[b].2))
            .then(a.cmp(&b))
    });
    if let Some(window) = options.energy_window
        && let Some(lowest) = order
            .iter()
            .find(|&&i| optimized[i].1 == 0)
            .map(|&i| optimized[i].2)
    {
        order.retain(|&i| optimized[i].2 <= lowest + window);
    }
    let ranked: Vec<Vec<[f64; 3]>> = order.iter().map(|&i| optimized[i].0.clone()).collect();
    let (mut kept, primary_count) = if let Some(fill) = fill_rms_threshold {
        prune_with_fill(
            mh,
            &ranked,
            options.rms_threshold,
            fill,
            true,
            options.max_conformers,
        )
    } else {
        let kept = prune_with_limit(
            mh,
            &ranked,
            options.rms_threshold,
            true,
            options.max_conformers,
        );
        let count = kept.len();
        (kept, count)
    };
    if let CompactFirst::Basin { kt, radius } = first {
        let energies: Vec<f64> = order.iter().map(|&i| optimized[i].2).collect();
        let threshold = options.rms_threshold;
        basin_to_front(
            mh,
            &ranked,
            &energies,
            &mut kept,
            primary_count,
            (kt, radius),
            threshold,
        );
    }
    let conformers = kept
        .into_iter()
        .map(|k| {
            let i = order[k];
            CompactConformer {
                coords: optimized[i].0.clone(),
                energy: optimized[i].2,
                converged: optimized[i].1 == 0,
                candidate_index: i,
            }
        })
        .collect();
    Ok(CompactFilledEnsemble {
        ensemble: CompactEnsemble {
            conformers,
            embedded: count,
            force_field,
        },
        primary_count,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn mol(smiles: &str) -> Molecule {
        chematic_chem::add_hydrogens(&chematic_smiles::parse(smiles).unwrap())
    }

    #[test]
    fn pose_accuracy_preset_is_compact10_with_distance_dielectric() {
        let mh = mol("OCC(N)C(=O)O");
        let preset = pose_accuracy_conformer_ensemble(&mh, 7).unwrap();
        let embed = RdkitEmbedOptions {
            random_seed: 7,
            ..Default::default()
        };
        let explicit = compact_conformer_ensemble_with_dielectric(
            &mh,
            &embed,
            &CompactEnsembleOptions::default(),
            CompactDielectric::Distance(4.0),
        )
        .unwrap();
        assert_eq!(preset.embedded, 50);
        assert!(!preset.conformers.is_empty() && preset.conformers.len() <= 10);
        assert_eq!(preset.force_field, explicit.force_field);
        assert_eq!(preset.conformers.len(), explicit.conformers.len());
        for (a, b) in preset.conformers.iter().zip(&explicit.conformers) {
            assert_eq!(a.candidate_index, b.candidate_index);
            assert_eq!(a.coords, b.coords);
            assert_eq!(a.energy, b.energy);
        }
    }

    #[test]
    fn fill_preserves_the_primary_prefix_and_respects_bounds() {
        let mh = mol("CCCCO");
        let options = CompactEnsembleOptions {
            candidates: 8,
            max_conformers: 6,
            rms_threshold: 10.0,
            max_iters: 200,
            energy_window: None,
        };
        let embed = RdkitEmbedOptions {
            random_seed: 42,
            ..Default::default()
        };
        let primary = compact_conformer_ensemble(&mh, &embed, &options).unwrap();
        let filled = compact_conformer_ensemble_with_fill(&mh, &embed, &options, 0.0).unwrap();
        assert_eq!(primary.conformers.len(), 1);
        assert_eq!(filled.primary_count, primary.conformers.len());
        assert_eq!(filled.ensemble.conformers.len(), 6);
        for (before, after) in primary.conformers.iter().zip(&filled.ensemble.conformers) {
            assert_eq!(before.candidate_index, after.candidate_index);
            assert_eq!(before.coords, after.coords);
            assert_eq!(before.energy, after.energy);
            assert_eq!(before.converged, after.converged);
        }
        let mut indices = filled
            .ensemble
            .conformers
            .iter()
            .map(|c| c.candidate_index)
            .collect::<Vec<_>>();
        indices.sort_unstable();
        indices.dedup();
        assert_eq!(indices.len(), 6);
        for bad in [-1.0, 10.1, f64::NAN, f64::INFINITY] {
            assert!(compact_conformer_ensemble_with_fill(&mh, &embed, &options, bad).is_err());
        }
        let unchanged = compact_conformer_ensemble_with_fill(&mh, &embed, &options, 10.0).unwrap();
        assert_eq!(unchanged.primary_count, unchanged.ensemble.conformers.len());
    }

    #[test]
    fn uff_uses_each_conformers_initial_geometry() {
        let mh = mol("FP(F)(F)(F)F");
        let embedded = rdkit_embed_multiple_confs(&mh, 8, &RdkitEmbedOptions::default()).unwrap();
        assert_eq!(embedded.len(), 8);
        let (results, force_field) =
            minimize_all(&mh, embedded.clone(), 50, CompactDielectric::default()).unwrap();
        assert_eq!(force_field, CompactEnsembleForceField::Uff);
        for (input, (coords, status, energy)) in embedded.iter().zip(results) {
            let field = chematic_ff::rdkit_uff::RdkitUffField::new(&mh, input, 10.0, true);
            let mut expected = input.as_flattened().to_vec();
            let (expected_status, _) = field.optimize(&mut expected, 50);
            let expected_energy = field.energy(&expected);
            assert_eq!(status, expected_status);
            assert!((energy - expected_energy).abs() <= 1e-9 * expected_energy.abs().max(1.0));
            assert!(
                coords
                    .as_flattened()
                    .iter()
                    .zip(expected)
                    .all(|(a, b)| (a - b).abs() < 1e-10)
            );
        }
    }

    #[test]
    fn returns_distinct_low_energy_conformers() {
        let mh = mol("CCCCOc1ccc(CC(=O)NCCN2CCOCC2)cc1");
        let options = CompactEnsembleOptions {
            candidates: 20,
            max_conformers: 5,
            ..Default::default()
        };
        let ensemble =
            compact_conformer_ensemble(&mh, &RdkitEmbedOptions::default(), &options).unwrap();
        assert_eq!(ensemble.embedded, 20);
        assert_eq!(ensemble.force_field, CompactEnsembleForceField::Mmff94);
        let confs = &ensemble.conformers;
        assert!(!confs.is_empty() && confs.len() <= 5);
        let converged: Vec<f64> = confs
            .iter()
            .filter(|c| c.converged)
            .map(|c| c.energy)
            .collect();
        assert!(converged.windows(2).all(|w| w[0] <= w[1]));
        let coords: Vec<Vec<[f64; 3]>> = confs.iter().map(|c| c.coords.clone()).collect();
        // Every pair is at least the threshold apart, so pruning keeps all.
        assert_eq!(
            rdkit_prune_conformers_by_rms(&mh, &coords, 1.0, true).len(),
            confs.len()
        );
    }

    #[test]
    fn falls_back_to_uff_without_mmff_types() {
        let options = CompactEnsembleOptions {
            candidates: 6,
            max_conformers: 3,
            ..Default::default()
        };
        for smiles in ["OB(O)c1ccccc1CCO", "C[Se]C"] {
            let mh = mol(smiles);
            let ensemble =
                compact_conformer_ensemble(&mh, &RdkitEmbedOptions::default(), &options).unwrap();
            assert_eq!(
                ensemble.force_field,
                CompactEnsembleForceField::Uff,
                "{smiles}"
            );
            assert!(!ensemble.conformers.is_empty(), "{smiles}");
        }
    }

    #[test]
    fn rejects_incomplete_uff_parameterization() {
        // Both can embed, but neither MMFF94 nor UFF has their atom types.
        // The aromatic Se case differs from supported aliphatic selenium.
        let options = CompactEnsembleOptions {
            candidates: 1,
            max_conformers: 1,
            ..Default::default()
        };
        for smiles in ["C[Xe]", "c1cc[se]c1"] {
            let mh = mol(smiles);
            assert!(!chematic_ff::rdkit_uff::rdkit_uff_has_all_params(&mh));
            let positions = vec![vec![[0.0; 3]; mh.atom_count()]];
            let error = minimize_all(&mh, positions, 0, CompactDielectric::default())
                .expect_err("incomplete UFF must not produce a scored ensemble");
            assert!(error.to_string().contains("UFF"), "{smiles}: {error}");
            match compact_conformer_ensemble(&mh, &RdkitEmbedOptions::default(), &options) {
                Err(error) => assert!(error.to_string().contains("UFF"), "{smiles}: {error}"),
                Ok(ensemble) => {
                    // Whether an initial geometry embeds can vary by target.
                    assert_eq!(ensemble.embedded, 0, "{smiles}");
                    assert_eq!(
                        ensemble.force_field,
                        CompactEnsembleForceField::NotEvaluated
                    );
                    assert!(ensemble.conformers.is_empty());
                }
            }
        }
    }

    #[test]
    fn no_embedding_reports_no_force_field() {
        // The deterministic seed fails to embed this unsupported Fe complex;
        // an empty output must not claim that MMFF was prepared or used.
        let mh = mol("C12C3=C4C5=C1[Fe]23456789C%10C6=C7C8=C9%10");
        let options = CompactEnsembleOptions {
            candidates: 1,
            max_conformers: 1,
            ..Default::default()
        };
        match compact_conformer_ensemble(&mh, &RdkitEmbedOptions::default(), &options) {
            Ok(ensemble) => {
                assert_eq!(ensemble.embedded, 0);
                assert!(ensemble.conformers.is_empty());
                assert_eq!(
                    ensemble.force_field,
                    CompactEnsembleForceField::NotEvaluated
                );
                assert_eq!(ensemble.force_field.as_str(), "NOT_EVALUATED");
            }
            Err(RdkitEmbedMmffError::ForceField(reason)) => {
                // If a platform embeds the complex, both force fields still
                // lack its parameters, and no partial score may be returned.
                assert!(reason.contains("UFF is missing parameters"));
            }
            Err(error) => panic!("unexpected error: {error}"),
        }
    }

    #[test]
    fn energy_window_and_validation() {
        let mh = mol("CCCCCCO");
        let embed = RdkitEmbedOptions::default();
        let tight = CompactEnsembleOptions {
            candidates: 10,
            rms_threshold: 0.0,
            energy_window: Some(0.0),
            ..Default::default()
        };
        let ensemble = compact_conformer_ensemble(&mh, &embed, &tight).unwrap();
        let lowest = ensemble.conformers[0].energy;
        assert!(ensemble.conformers.iter().all(|c| c.energy <= lowest));
        for bad in [
            CompactEnsembleOptions {
                candidates: 0,
                ..Default::default()
            },
            CompactEnsembleOptions {
                rms_threshold: f64::NAN,
                ..Default::default()
            },
            CompactEnsembleOptions {
                energy_window: Some(-1.0),
                ..Default::default()
            },
        ] {
            assert!(compact_conformer_ensemble(&mh, &embed, &bad).is_err());
        }
    }

    #[test]
    fn distance_dielectric_minimizes_ranks_and_reports_with_its_own_model() {
        let mh = mol("OCCCCC(=O)O");
        let embed = RdkitEmbedOptions {
            random_seed: 7,
            ..Default::default()
        };
        let options = CompactEnsembleOptions {
            candidates: 12,
            max_conformers: 6,
            rms_threshold: 0.5,
            ..Default::default()
        };
        let plain = compact_conformer_ensemble(&mh, &embed, &options).unwrap();
        let same = compact_conformer_ensemble_with_dielectric(
            &mh,
            &embed,
            &options,
            CompactDielectric::Constant(1.0),
        )
        .unwrap();
        assert_eq!(plain.conformers.len(), same.conformers.len());
        for (a, b) in plain.conformers.iter().zip(&same.conformers) {
            assert_eq!(a.coords, b.coords);
            assert_eq!(a.energy.to_bits(), b.energy.to_bits());
        }
        let screened = compact_conformer_ensemble_with_dielectric(
            &mh,
            &embed,
            &options,
            CompactDielectric::Distance(4.0),
        )
        .unwrap();
        assert_eq!(screened.force_field, CompactEnsembleForceField::Mmff94);
        assert!(!screened.conformers.is_empty());
        let mut field = chematic_ff::rdkit_mmff::RdkitMmffField::new(
            &mh,
            &screened.conformers[0].coords,
            100.0,
            true,
        )
        .unwrap();
        field.set_dielectric_constant(4.0).unwrap();
        field.set_distance_dependent_dielectric(true);
        for pair in screened.conformers.windows(2) {
            if pair[0].converged == pair[1].converged {
                assert!(pair[0].energy <= pair[1].energy);
            }
        }
        for c in &screened.conformers {
            assert_eq!(
                field.energy(c.coords.as_flattened()).to_bits(),
                c.energy.to_bits()
            );
        }
        assert_ne!(plain.conformers[0].energy, screened.conformers[0].energy);
        let filled = compact_conformer_ensemble_with_fill_and_dielectric(
            &mh,
            &embed,
            &options,
            0.25,
            CompactDielectric::Distance(4.0),
        )
        .unwrap();
        assert_eq!(filled.primary_count, screened.conformers.len());
        for (a, b) in screened.conformers.iter().zip(&filled.ensemble.conformers) {
            assert_eq!(a.candidate_index, b.candidate_index);
        }
        for bad in [
            CompactDielectric::Distance(0.0),
            CompactDielectric::Constant(f64::NAN),
        ] {
            assert!(
                compact_conformer_ensemble_with_dielectric(&mh, &embed, &options, bad).is_err()
            );
        }
        assert!(
            compact_conformer_ensemble_with_fill_and_dielectric(
                &mh,
                &embed,
                &options,
                1.0,
                CompactDielectric::default(),
            )
            .is_err()
        );
    }

    #[test]
    fn uff_fallback_ignores_the_dielectric() {
        let mh = mol("CCB(O)O");
        let options = CompactEnsembleOptions {
            candidates: 4,
            max_conformers: 2,
            ..Default::default()
        };
        let embed = RdkitEmbedOptions::default();
        let plain = compact_conformer_ensemble(&mh, &embed, &options).unwrap();
        let screened = compact_conformer_ensemble_with_dielectric(
            &mh,
            &embed,
            &options,
            CompactDielectric::Distance(4.0),
        )
        .unwrap();
        assert_eq!(screened.force_field, CompactEnsembleForceField::Uff);
        assert_eq!(plain.conformers[0].coords, screened.conformers[0].coords);
    }

    #[test]
    fn basin_first_reorders_the_energy_first_set() {
        let mh = mol("OCCCCC(=O)NCCO");
        let embed = RdkitEmbedOptions::default();
        let options = CompactEnsembleOptions {
            candidates: 12,
            max_conformers: 4,
            ..Default::default()
        };
        let energy = compact_conformer_ensemble_with_selection(
            &mh,
            &embed,
            &options,
            CompactDielectric::Distance(4.0),
            CompactFirst::LowestEnergy,
        )
        .unwrap();
        let plain = compact_conformer_ensemble_with_dielectric(
            &mh,
            &embed,
            &options,
            CompactDielectric::Distance(4.0),
        )
        .unwrap();
        assert_eq!(
            energy
                .conformers
                .iter()
                .map(|c| c.candidate_index)
                .collect::<Vec<_>>(),
            plain
                .conformers
                .iter()
                .map(|c| c.candidate_index)
                .collect::<Vec<_>>()
        );
        let basin = compact_conformer_ensemble_with_selection(
            &mh,
            &embed,
            &options,
            CompactDielectric::Distance(4.0),
            CompactFirst::BASIN,
        )
        .unwrap();
        assert!(!basin.conformers.is_empty());
        // Same conformers as energy first; one moved to the front.
        let ids = |e: &CompactEnsemble| {
            e.conformers
                .iter()
                .map(|c| c.candidate_index)
                .collect::<Vec<_>>()
        };
        let (mut a, mut b) = (ids(&basin), ids(&energy));
        let front = a[0];
        b.retain(|&i| i != front);
        assert_eq!(a.remove(0), front);
        assert_eq!(a, b);
        for pair in basin.conformers[1..].windows(2) {
            if pair[0].converged == pair[1].converged {
                assert!(pair[0].energy <= pair[1].energy);
            }
        }
        // A huge radius puts everything in one basin, so the lowest energy wins.
        let wide = compact_conformer_ensemble_with_selection(
            &mh,
            &embed,
            &options,
            CompactDielectric::Distance(4.0),
            CompactFirst::Basin {
                kt: 1.0,
                radius: 1e6,
            },
        )
        .unwrap();
        assert_eq!(
            wide.conformers[0].candidate_index,
            plain.conformers[0].candidate_index
        );
        for bad in [
            CompactFirst::Basin {
                kt: 0.0,
                radius: 1.0,
            },
            CompactFirst::Basin {
                kt: 1.0,
                radius: f64::NAN,
            },
        ] {
            assert!(
                compact_conformer_ensemble_with_selection(
                    &mh,
                    &embed,
                    &options,
                    CompactDielectric::default(),
                    bad
                )
                .is_err()
            );
        }
        assert_eq!(CompactFirst::default(), CompactFirst::LowestEnergy);
    }

    #[test]
    fn basin_pick_prefers_the_populated_basin() {
        let mh = mol("CCO");
        let n = mh.atom_count();
        let base: Vec<[f64; 3]> = (0..n)
            .map(|i| [i as f64 * 1.3, (i % 2) as f64, 0.0])
            .collect();
        let shifted = |d: f64| -> Vec<[f64; 3]> {
            base.iter()
                .enumerate()
                .map(|(i, p)| [p[0], p[1], if i < 3 { i as f64 * d } else { 0.0 }])
                .collect()
        };
        // Conformer 0: lowest energy, alone. Conformers 1-3: a tight basin slightly higher.
        let coords = vec![shifted(3.0), shifted(0.0), shifted(0.01), shifted(0.02)];
        let energies = [0.0, 0.5, 0.6, 0.7];
        assert_eq!(
            boltzmann_basin_pick(&mh, &coords, &energies, 1.0, 1.0),
            Some(1)
        );
        assert_eq!(
            boltzmann_basin_pick(&mh, &coords, &energies, 0.01, 1.0),
            Some(0)
        );
        assert_eq!(boltzmann_basin_pick(&mh, &[], &[], 1.0, 1.0), None);
    }
}
