//! RDKit `EmbedParameters` fields beyond [`RdkitEmbedOptions`]:
//! `useRandomCoords`, `boxSizeMult`, `randNegEig`, `optimizerForceTol`,
//! `basinThresh`, `timeout`, `enableSequentialRandomSeeds`,
//! `trackFailures`, `SetBoundsMat`, `boundsMatForceScaling` and `CPCI`.

#[cfg(not(all(target_arch = "wasm32", target_os = "unknown")))]
use rayon::prelude::*;

use super::super::embed::{Deadline, EXCEEDED_TIMEOUT, FailureCounts, past_deadline};
use super::ensemble_seed::conformer_seed;
use super::{
    BoundsMatrix, Molecule, PreparedFragment, RdkitEmbedError, RdkitEmbedOptions,
    embed_prepared_fragment_ext, finish_prepared_fragment, prepare_fragments, validate_options,
};

/// RDKit `EmbedParameters::failures` after an embedding call: how many
/// attempts were rejected at each stage, indexed like
/// [`crate::rdkit_embed::RDKIT_EMBED_FAILURE_CAUSES`] (`EmbedFailureCauses`).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
#[non_exhaustive]
pub struct RdkitEmbedFailureCounts {
    pub counts: [u32; 15],
}

impl RdkitEmbedFailureCounts {
    /// `(cause name, count)` pairs in RDKit's enum order.
    pub fn named(&self) -> impl Iterator<Item = (&'static str, u32)> + '_ {
        super::super::embed::RDKIT_EMBED_FAILURE_CAUSES
            .iter()
            .copied()
            .zip(self.counts.iter().copied())
    }

    fn add(&mut self, other: &FailureCounts) {
        for (total, count) in self.counts.iter_mut().zip(other) {
            *total += count;
        }
    }
}

/// The rest of RDKit 2026.09.3's `EmbedParameters` used by
/// [`rdkit_embed_molecule_ext`] and [`rdkit_embed_multiple_confs_ext`].
///
/// Defaults are RDKit's, so `RdkitEmbedExtraOptions::default()` gives the same
/// coordinates as [`super::rdkit_embed_molecule`].
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct RdkitEmbedExtraOptions {
    /// `useRandomCoords`: start each attempt from uniform random coordinates
    /// (four dimensions) instead of metric-matrix embedding, as RDKit
    /// recommends for large or highly constrained molecules. RDKit then also
    /// runs the fourth-dimension minimization and sets `basinThresh` to 1e8.
    pub use_random_coords: bool,
    /// `boxSizeMult`: the random-coordinate box edge is `5 * boxSizeMult`
    /// for positive values and `-boxSizeMult` (an absolute edge length) for
    /// negative values. Zero is rejected (RDKit's `bad boxSize`).
    pub box_size_mult: f64,
    /// `randNegEig`: replace negative metric-matrix eigenvalues by random
    /// values instead of failing the attempt.
    pub rand_neg_eig: bool,
    /// `optimizerForceTol` of the distance-geometry and ETK minimizations.
    pub optimizer_force_tol: f64,
    /// `basinThresh` of the distance-violation terms (ignored, as in RDKit,
    /// when `use_random_coords` is set).
    pub basin_thresh: f64,
    /// `timeout` in seconds for the whole call (0: none). Conformers not
    /// finished in time are dropped and `EXCEEDED_TIMEOUT` is counted, as in
    /// RDKit; results then depend on machine speed. Not available on WASM.
    pub timeout: u32,
    /// `enableSequentialRandomSeeds`: conformer `i` uses seed
    /// `randomSeed + i + 1` instead of RDKit's multiplicative schedule (so
    /// even a single embedding uses `randomSeed + 1`).
    pub enable_sequential_random_seeds: bool,
    /// `SetBoundsMat`: a user distance-bounds matrix (N x N, upper bounds
    /// above the diagonal, lower bounds below, as
    /// [`crate::rdkit_embed::rdkit_bounds_matrix`] returns it) used as given,
    /// without triangle smoothing. As in RDKit it must match the atom count
    /// (hydrogens included) and is ignored for multi-fragment molecules.
    pub bounds_matrix: Option<Vec<Vec<f64>>>,
    /// `boundsMatForceScaling`: force-constant scale of the bounds-matrix
    /// distance terms in the ETK minimization.
    pub bounds_mat_force_scaling: f64,
    /// `CPCI`: custom pairwise charge-like interactions `(i, j, q_i * q_j)`
    /// added to the ETKDG/KDG minimization as MMFF electrostatics
    /// (`332.0716 q / (r + 0.05)`, RDKit's `dielModel` 1). Single-fragment
    /// molecules only; not available with `et_version` 4.
    pub cpci: Vec<(usize, usize, f64)>,
}

impl Default for RdkitEmbedExtraOptions {
    fn default() -> Self {
        Self {
            use_random_coords: false,
            box_size_mult: 2.0,
            rand_neg_eig: true,
            optimizer_force_tol: 1e-3,
            basin_thresh: 5.0,
            timeout: 0,
            enable_sequential_random_seeds: false,
            bounds_matrix: None,
            bounds_mat_force_scaling: 1.0,
            cpci: Vec::new(),
        }
    }
}

impl RdkitEmbedExtraOptions {
    /// Set `useRandomCoords`.
    pub fn with_random_coords(mut self, use_random_coords: bool) -> Self {
        self.use_random_coords = use_random_coords;
        self
    }

    /// Set `boxSizeMult`.
    pub fn with_box_size_mult(mut self, box_size_mult: f64) -> Self {
        self.box_size_mult = box_size_mult;
        self
    }

    /// Set `randNegEig`.
    pub fn with_rand_neg_eig(mut self, rand_neg_eig: bool) -> Self {
        self.rand_neg_eig = rand_neg_eig;
        self
    }

    /// Set `optimizerForceTol`.
    pub fn with_optimizer_force_tol(mut self, optimizer_force_tol: f64) -> Self {
        self.optimizer_force_tol = optimizer_force_tol;
        self
    }

    /// Set `basinThresh`.
    pub fn with_basin_thresh(mut self, basin_thresh: f64) -> Self {
        self.basin_thresh = basin_thresh;
        self
    }

    /// Set `timeout` (seconds, 0 for none).
    pub fn with_timeout(mut self, timeout: u32) -> Self {
        self.timeout = timeout;
        self
    }

    /// Set `enableSequentialRandomSeeds`.
    pub fn with_sequential_random_seeds(mut self, enable: bool) -> Self {
        self.enable_sequential_random_seeds = enable;
        self
    }

    /// Set `SetBoundsMat` (`None` for RDKit's own bounds).
    pub fn with_bounds_matrix(mut self, bounds_matrix: Option<Vec<Vec<f64>>>) -> Self {
        self.bounds_matrix = bounds_matrix;
        self
    }

    /// Set `boundsMatForceScaling`.
    pub fn with_bounds_mat_force_scaling(mut self, scaling: f64) -> Self {
        self.bounds_mat_force_scaling = scaling;
        self
    }

    /// Set `CPCI` pairwise charge products.
    pub fn with_cpci(mut self, cpci: Vec<(usize, usize, f64)>) -> Self {
        self.cpci = cpci;
        self
    }

    /// Random-coordinate box edge length (Å), RDKit's `boxSize`.
    pub(crate) fn box_size(&self) -> f64 {
        if self.box_size_mult > 0.0 {
            5.0 * self.box_size_mult
        } else {
            -self.box_size_mult
        }
    }

    fn validate(&self) -> Result<(), RdkitEmbedError> {
        if !self.box_size_mult.is_finite()
            || self.box_size_mult == 0.0
            || !self.box_size().is_finite()
        {
            return Err(RdkitEmbedError::RdkitException(
                "bad boxSize: boxSizeMult and derived box size must be finite and non-zero".into(),
            ));
        }
        if !(self.optimizer_force_tol.is_finite() && self.optimizer_force_tol > 0.0) {
            return Err(RdkitEmbedError::Unsupported(
                "optimizerForceTol must be positive and finite".into(),
            ));
        }
        if !(self.basin_thresh.is_finite() && self.basin_thresh > 0.0) {
            return Err(RdkitEmbedError::Unsupported(
                "basinThresh must be positive and finite".into(),
            ));
        }
        if !self.bounds_mat_force_scaling.is_finite() {
            return Err(RdkitEmbedError::Unsupported(
                "boundsMatForceScaling must be finite".into(),
            ));
        }
        if self
            .bounds_matrix
            .iter()
            .flatten()
            .flatten()
            .any(|v| v.is_nan())
        {
            return Err(RdkitEmbedError::Unsupported(
                "boundsMat contains NaN".into(),
            ));
        }
        if self.cpci.iter().any(|&(i, j, q)| i == j || !q.is_finite()) {
            return Err(RdkitEmbedError::Unsupported(
                "CPCI pairs need two different atoms and a finite charge product".into(),
            ));
        }
        #[cfg(all(target_arch = "wasm32", target_os = "unknown"))]
        if self.timeout > 0 {
            return Err(RdkitEmbedError::Unsupported(
                "timeout needs a clock, which this WASM build does not have".into(),
            ));
        }
        Ok(())
    }

    fn deadline(&self) -> Option<Deadline> {
        #[cfg(not(all(target_arch = "wasm32", target_os = "unknown")))]
        {
            (self.timeout > 0).then(|| {
                std::time::Instant::now() + std::time::Duration::from_secs(self.timeout.into())
            })
        }
        #[cfg(all(target_arch = "wasm32", target_os = "unknown"))]
        {
            None
        }
    }

    /// The seed of conformer `index` (`embedHelper_`): sequential seeds, or
    /// RDKit's multiplicative schedule with its overflow hash.
    fn conformer_seed(&self, base: i32, index: usize) -> Result<i32, RdkitEmbedError> {
        if self.enable_sequential_random_seeds {
            return i32::try_from(index)
                .ok()
                .and_then(|i| base.checked_add(i)?.checked_add(1))
                .ok_or_else(|| {
                    RdkitEmbedError::Unsupported(
                        "sequential conformer seed overflows a signed 32-bit integer".into(),
                    )
                });
        }
        match conformer_seed(base, index) {
            Err(_) if base > 0 => Ok(rdkit_seed_hash(base, index)),
            other => other,
        }
    }
}

/// RDKit's seed for conformer `ci` when `(ci + 1) * randomSeed` overflows.
fn rdkit_seed_hash(base: i32, ci: usize) -> i32 {
    let big_seed = base as u64;
    let n = ci as u64 + 1;
    let max_val = n.max(big_seed);
    let big_num = big_seed.wrapping_add(max_val.wrapping_mul(n));
    let mask = 0x7fff_ffffu64;
    let folded = (big_num & mask) ^ (big_num >> 31);
    (folded & mask) as i32
}

/// `EmbedMultipleConfs`' per-fragment setup with the user `boundsMat`,
/// `boundsMatForceScaling` and `CPCI`.
fn prepare_fragments_ext(
    mh: &Molecule,
    o: &RdkitEmbedOptions,
    extra: &RdkitEmbedExtraOptions,
) -> Result<Vec<PreparedFragment>, RdkitEmbedError> {
    let n = mh.atom_count();
    let single = || -> Result<_, RdkitEmbedError> {
        let view = chematic_smiles::rdkit_mol_view(mh)
            .map_err(|e| RdkitEmbedError::Unsupported(e.to_string()))?;
        Ok((view.fragments().len() == 1).then_some(view))
    };
    let mut prepared = match &extra.bounds_matrix {
        Some(matrix) => match single()? {
            Some(view) => {
                if matrix.len() != n || matrix.iter().any(|row| row.len() != n) {
                    return Err(RdkitEmbedError::RdkitException(
                        "size of boundsMat provided does not match the number of atoms in the \
                         molecule."
                            .into(),
                    ));
                }
                let bounds = BoundsMatrix::from_raw(n, matrix.concat());
                // RDKit skips setTopolBounds here, so no forced amide/ester
                // torsions are recorded.
                vec![finish_prepared_fragment(
                    (0..n).collect(),
                    view,
                    o,
                    None,
                    None,
                    bounds,
                    Vec::new(),
                )?]
            }
            // RDKit: "The boundsMat will be ignored."
            None => prepare_fragments(mh, o)?,
        },
        None => prepare_fragments(mh, o)?,
    };
    if !extra.cpci.is_empty() {
        if o.et_version == 4 {
            return Err(RdkitEmbedError::Unsupported(
                "CPCI is not supported with ETversion 4".into(),
            ));
        }
        if prepared.len() != 1 {
            return Err(RdkitEmbedError::Unsupported(
                "CPCI needs a single-fragment molecule".into(),
            ));
        }
        if extra.cpci.iter().any(|&(i, j, _)| i >= n || j >= n) {
            return Err(RdkitEmbedError::Unsupported(
                "CPCI atom index out of range".into(),
            ));
        }
        let mut cpci = extra.cpci.clone();
        cpci.sort_by_key(|&(i, j, _)| (i, j));
        if cpci
            .windows(2)
            .any(|w| (w[0].0, w[0].1) == (w[1].0, w[1].1))
        {
            return Err(RdkitEmbedError::Unsupported("duplicate CPCI pair".into()));
        }
        prepared[0].cpci = cpci;
    }
    for fragment in &mut prepared {
        if let Some(details) = &mut fragment.details {
            details.bounds_mat_force_scaling = extra.bounds_mat_force_scaling;
        }
    }
    Ok(prepared)
}

fn embed_fragments(
    prepared: &[PreparedFragment],
    o: &RdkitEmbedOptions,
    extra: &RdkitEmbedExtraOptions,
    seed: i32,
    deadline: Option<Deadline>,
    failures: &mut FailureCounts,
) -> Result<Vec<[f64; 3]>, RdkitEmbedError> {
    let atom_count = prepared
        .iter()
        .flat_map(|fragment| fragment.source_atoms.iter())
        .copied()
        .max()
        .map_or(0, |atom| atom + 1);
    let mut out = vec![[0.0; 3]; atom_count];
    for fragment in prepared {
        let xyz = embed_prepared_fragment_ext(
            fragment, o, extra, seed, false, false, deadline, failures,
        )?;
        for (local, &source) in fragment.source_atoms.iter().enumerate() {
            out[source] = xyz[local];
        }
    }
    Ok(out)
}

/// [`super::rdkit_embed_molecule`] with the [`RdkitEmbedExtraOptions`]
/// fields of RDKit's `EmbedParameters` (`EmbedMolecule(mh, params)`).
pub fn rdkit_embed_molecule_ext(
    mh: &Molecule,
    o: &RdkitEmbedOptions,
    extra: &RdkitEmbedExtraOptions,
) -> Result<Vec<[f64; 3]>, RdkitEmbedError> {
    let (coords, _) = rdkit_embed_molecule_tracked(mh, o, extra)?;
    coords.ok_or(RdkitEmbedError::Failed)
}

/// [`rdkit_embed_molecule_ext`] with RDKit's `trackFailures` counts. The
/// coordinates are `None` where RDKit returns -1; input and setup errors
/// remain errors.
#[allow(clippy::type_complexity)]
pub fn rdkit_embed_molecule_tracked(
    mh: &Molecule,
    o: &RdkitEmbedOptions,
    extra: &RdkitEmbedExtraOptions,
) -> Result<(Option<Vec<[f64; 3]>>, RdkitEmbedFailureCounts), RdkitEmbedError> {
    let (mut confs, failures) = embed_confs(mh, 1, o, extra, extra.deadline())?;
    Ok((confs.pop().flatten(), failures))
}

/// [`super::rdkit_embed_multiple_confs`] with the [`RdkitEmbedExtraOptions`]
/// fields (`EmbedMultipleConfs(mh, numConfs, params)`). Failed attempts are
/// omitted, as in `rdkit_embed_multiple_confs`.
pub fn rdkit_embed_multiple_confs_ext(
    mh: &Molecule,
    num_confs: usize,
    o: &RdkitEmbedOptions,
    extra: &RdkitEmbedExtraOptions,
) -> Result<Vec<Vec<[f64; 3]>>, RdkitEmbedError> {
    Ok(rdkit_embed_multiple_confs_tracked(mh, num_confs, o, extra)?.0)
}

/// [`rdkit_embed_multiple_confs_ext`] with RDKit's `trackFailures` counts
/// summed over all conformers and fragments.
#[allow(clippy::type_complexity)]
pub fn rdkit_embed_multiple_confs_tracked(
    mh: &Molecule,
    num_confs: usize,
    o: &RdkitEmbedOptions,
    extra: &RdkitEmbedExtraOptions,
) -> Result<(Vec<Vec<[f64; 3]>>, RdkitEmbedFailureCounts), RdkitEmbedError> {
    let (confs, failures) = embed_confs(mh, num_confs, o, extra, extra.deadline())?;
    Ok((confs.into_iter().flatten().collect(), failures))
}

#[allow(clippy::type_complexity)]
fn embed_confs(
    mh: &Molecule,
    num_confs: usize,
    o: &RdkitEmbedOptions,
    extra: &RdkitEmbedExtraOptions,
    deadline: Option<Deadline>,
) -> Result<(Vec<Option<Vec<[f64; 3]>>>, RdkitEmbedFailureCounts), RdkitEmbedError> {
    validate_options(mh, o)?;
    extra.validate()?;
    let mut failures = RdkitEmbedFailureCounts::default();
    if num_confs == 0 {
        return Ok((Vec::new(), failures));
    }
    let prepared = match prepare_fragments_ext(mh, o, extra) {
        Ok(prepared) => prepared,
        Err(RdkitEmbedError::Failed) => return Ok((vec![None; num_confs], failures)),
        Err(error) => return Err(error),
    };
    extra.conformer_seed(o.random_seed, num_confs - 1)?;
    let attempt =
        |index: usize| -> Result<(Option<Vec<[f64; 3]>>, FailureCounts), RdkitEmbedError> {
            let seed = extra.conformer_seed(o.random_seed, index)?;
            let mut counts = [0; 15];
            match embed_fragments(&prepared, o, extra, seed, deadline, &mut counts) {
                Ok(coords) => Ok((Some(coords), counts)),
                Err(RdkitEmbedError::Failed) => Ok((None, counts)),
                Err(error) => Err(error),
            }
        };
    #[cfg(not(all(target_arch = "wasm32", target_os = "unknown")))]
    let attempts: Vec<_> = (0..num_confs).into_par_iter().map(attempt).collect();
    #[cfg(all(target_arch = "wasm32", target_os = "unknown"))]
    let attempts: Vec<_> = (0..num_confs).map(attempt).collect();
    let mut conformers = Vec::with_capacity(num_confs);
    for attempt in attempts {
        let (coords, counts) = attempt?;
        failures.add(&counts);
        conformers.push(coords);
    }
    if past_deadline(deadline.as_ref()) {
        // RDKit drops every conformer when the call runs out of time.
        failures.counts[EXCEEDED_TIMEOUT] += 1;
        return Ok((vec![None; num_confs], failures));
    }
    Ok((conformers, failures))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rdkit_embed::rdkit_embed_molecule;

    fn mh(smiles: &str) -> Molecule {
        chematic_chem::add_hydrogens(&chematic_smiles::parse(smiles).unwrap())
    }

    #[test]
    fn random_coordinate_box_rejects_overflow() {
        let invalid = RdkitEmbedExtraOptions::default()
            .with_random_coords(true)
            .with_box_size_mult(f64::MAX);
        assert!(matches!(
            invalid.validate(),
            Err(RdkitEmbedError::RdkitException(_))
        ));
        assert!(matches!(
            rdkit_embed_molecule_ext(&mh("CC"), &RdkitEmbedOptions::default(), &invalid),
            Err(RdkitEmbedError::RdkitException(_))
        ));
        let valid = RdkitEmbedExtraOptions::default().with_box_size_mult(-f64::MAX);
        assert!(valid.validate().is_ok());
    }

    #[test]
    fn default_extra_options_reproduce_rdkit_embed_molecule() {
        let m = mh("C[C@H](N)C(=O)O");
        let o = RdkitEmbedOptions::default();
        assert_eq!(
            rdkit_embed_molecule_ext(&m, &o, &RdkitEmbedExtraOptions::default()).unwrap(),
            rdkit_embed_molecule(&m, &o).unwrap()
        );
    }

    #[test]
    fn random_coords_embed_differs_and_is_deterministic() {
        let m = mh("CCOC(=O)c1ccccc1");
        let o = RdkitEmbedOptions::default();
        let extra = RdkitEmbedExtraOptions::default().with_random_coords(true);
        let a = rdkit_embed_molecule_ext(&m, &o, &extra).unwrap();
        assert_eq!(a, rdkit_embed_molecule_ext(&m, &o, &extra).unwrap());
        assert_ne!(a, rdkit_embed_molecule(&m, &o).unwrap());
        assert!(a.iter().flatten().all(|v| v.is_finite()));
        let absolute = extra.clone().with_box_size_mult(-10.0);
        assert_eq!(absolute.box_size(), 10.0);
        assert_eq!(extra.box_size(), 10.0);
        assert_eq!(rdkit_embed_molecule_ext(&m, &o, &absolute).unwrap(), a);
    }

    #[test]
    fn random_coords_match_rdkit_2026_09_3() {
        // RDKit 2026.09.3: EmbedMolecule(AddHs(m), ETKDGv3 with randomSeed=42,
        // useRandomCoords=True) for C[C@H](O)CC#N. Its arm64 wheels contract
        // multiply-adds (see `chematic_ff::rdkit_fp`), so the macOS arm64
        // wheel gives slightly different coordinates from the x86-64 one.
        let macos_arm64 = [
            [1.1543966519860012, 1.309426164243966, -0.052705064107842335],
            [0.9649697693535929, -0.07415139829922253, 0.5641888029803854],
            [
                1.0051834158072723,
                -0.9949549893525828,
                -0.48986827241521985,
            ],
            [
                -0.47876090411918226,
                -0.09561521879987632,
                1.0502688577261499,
            ],
            [-0.7286561164399745, 0.9556095943777351, 2.0449438710145786],
            [-0.9450178322750162, 1.7802102072545833, 2.832836611388342],
            [2.2340154150460023, 1.5279084573494113, -0.16324536271076986],
            [0.5991759929703979, 1.3099410640155422, -1.0079152701648832],
            [0.7471478449713553, 2.0487893130944395, 0.6652183196654189],
            [1.6891886371086053, -0.2975958111785922, 1.3548692466469858],
            [0.258865727874042, -0.7689165148480557, -1.1070833966710838],
            [
                -1.1069378514401482,
                0.01700785358707659,
                0.14249054860547547,
            ],
            [-0.7067891407724005, -1.0812033181420788, 1.5061082559411108],
        ];
        let linux_x86_64 = [
            [
                1.1635313277748234,
                1.3098476418124445,
                -0.044897187024747355,
            ],
            [0.9653424433491952, -0.071841519707093, 0.5674893839106279],
            [1.006147214654081, -0.9926361057858292, -0.4886412448793151],
            [
                -0.4744805115045228,
                -0.08839330401760381,
                1.0500893963091549,
            ],
            [-0.7342920111455532, 0.9543154173517264, 2.04580605466225],
            [-0.9510260896091833, 1.7771650862204085, 2.8299278957038774],
            [2.237136456185445, 1.5292645541247862, -0.1574937065271735],
            [0.5897355558850658, 1.3048000238902635, -0.9917006092639058],
            [0.7531903715764594, 2.0502118130099727, 0.6551629573009065],
            [1.6928397319917614, -0.3082012640470929, 1.350289459891501],
            [0.25441232834152927, -0.756431154316694, -1.1070650153908794],
            [
                -1.1054006119888418,
                0.007945381448674528,
                0.14236749184455677,
            ],
            [-0.7103545954396879, -1.0795911666816274, 1.4887722713617821],
        ];
        let expected = if chematic_ff::rdkit_fp::RDKIT_FMA {
            macos_arm64
        } else {
            linux_x86_64
        };
        let got = rdkit_embed_molecule_ext(
            &mh("C[C@H](O)CC#N"),
            &RdkitEmbedOptions::default(),
            &RdkitEmbedExtraOptions::default().with_random_coords(true),
        )
        .unwrap();
        assert_eq!(got.len(), expected.len());
        for (a, b) in got.iter().zip(&expected) {
            for k in 0..3 {
                assert!((a[k] - b[k]).abs() < 1e-4, "{a:?} vs {b:?}");
            }
        }
    }

    #[test]
    fn multiple_confs_ext_matches_single_embedding_seed_schedule() {
        let m = mh("CCCCO");
        let o = RdkitEmbedOptions::default();
        let extra = RdkitEmbedExtraOptions::default().with_random_coords(true);
        let confs = rdkit_embed_multiple_confs_ext(&m, 3, &o, &extra).unwrap();
        assert_eq!(confs.len(), 3);
        assert_eq!(confs[0], rdkit_embed_molecule_ext(&m, &o, &extra).unwrap());
        assert!(
            rdkit_embed_multiple_confs_ext(&m, 0, &o, &extra)
                .unwrap()
                .is_empty()
        );
    }

    #[test]
    fn failure_counts_match_rdkit_2026_09_3() {
        // RDKit 2026.09.3, ETKDGv3, randomSeed=42, trackFailures=True:
        // GetFailureCounts() after EmbedMolecule(AddHs(m)).
        for (smiles, expected) in [
            (
                "CC12C(=O)OC(=O)C1(C)C1CCC2O1",
                [0, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
            ),
            (
                "NNC(=O)NC(N)=O",
                [1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
            ),
            ("CCO", [0; 15]),
        ] {
            let (coords, failures) = rdkit_embed_molecule_tracked(
                &mh(smiles),
                &RdkitEmbedOptions::default(),
                &RdkitEmbedExtraOptions::default(),
            )
            .unwrap();
            assert!(coords.is_some(), "{smiles}");
            assert_eq!(failures.counts, expected, "{smiles}");
        }
        let names: Vec<_> = RdkitEmbedFailureCounts::default()
            .named()
            .map(|(n, _)| n)
            .collect();
        assert_eq!(names[0], "INITIAL_COORDS");
        assert_eq!(names[11], "EXCEEDED_TIMEOUT");
    }

    #[test]
    fn sequential_seeds_and_seed_overflow_follow_rdkit() {
        let m = mh("C[C@H](O)CC#N");
        let o = RdkitEmbedOptions::default();
        let sequential = RdkitEmbedExtraOptions::default().with_sequential_random_seeds(true);
        // RDKit: conformer i uses randomSeed + i + 1, even for one conformer.
        let seed43 = RdkitEmbedOptions {
            random_seed: 43,
            ..o.clone()
        };
        assert_eq!(
            rdkit_embed_molecule_ext(&m, &o, &sequential).unwrap(),
            rdkit_embed_molecule(&m, &seed43).unwrap()
        );
        assert_eq!(sequential.conformer_seed(42, 2).unwrap(), 45);
        assert!(sequential.conformer_seed(i32::MAX, 0).is_err());
        let plain = RdkitEmbedExtraOptions::default();
        assert_eq!(plain.conformer_seed(42, 2).unwrap(), 126);
        // (ci + 1) * randomSeed overflows: RDKit's folded hash.
        assert_eq!(
            plain.conformer_seed(i32::MAX - 9, 1).unwrap(),
            rdkit_seed_hash(i32::MAX - 9, 1)
        );
        assert!(plain.conformer_seed(i32::MAX - 9, 1).unwrap() >= 0);
        assert_eq!(plain.conformer_seed(0, 3).unwrap(), 4);
    }

    #[test]
    fn timeout_keeps_results_when_not_reached() {
        let m = mh("CCCCO");
        let o = RdkitEmbedOptions::default();
        let timed = RdkitEmbedExtraOptions::default().with_timeout(600);
        let (confs, failures) = rdkit_embed_multiple_confs_tracked(&m, 2, &o, &timed).unwrap();
        assert_eq!(
            confs,
            crate::rdkit_embed::rdkit_embed_multiple_confs(&m, 2, &o).unwrap()
        );
        assert_eq!(failures.counts[EXCEEDED_TIMEOUT], 0);
        let (none, failures) = rdkit_embed_multiple_confs_tracked(&m, 0, &o, &timed).unwrap();
        assert!(none.is_empty() && failures == RdkitEmbedFailureCounts::default());
    }

    #[test]
    fn expired_deadline_drops_every_conformer_like_rdkit() {
        let m = mh("C[C@H](N)C(=O)O");
        let past = std::time::Instant::now() - std::time::Duration::from_secs(1);
        let (confs, failures) = embed_confs(
            &m,
            3,
            &RdkitEmbedOptions::default(),
            &RdkitEmbedExtraOptions::default().with_random_coords(true),
            Some(past),
        )
        .unwrap();
        assert_eq!(confs, vec![None, None, None]);
        assert_eq!(failures.counts[EXCEEDED_TIMEOUT], 1);
    }

    #[test]
    fn invalid_extra_options_are_rejected() {
        let m = mh("CC");
        let o = RdkitEmbedOptions::default();
        for extra in [
            RdkitEmbedExtraOptions::default().with_box_size_mult(0.0),
            RdkitEmbedExtraOptions::default().with_box_size_mult(f64::NAN),
            RdkitEmbedExtraOptions::default().with_optimizer_force_tol(0.0),
            RdkitEmbedExtraOptions::default().with_basin_thresh(-1.0),
        ] {
            assert!(rdkit_embed_molecule_ext(&m, &o, &extra).is_err());
            assert!(rdkit_embed_multiple_confs_ext(&m, 2, &o, &extra).is_err());
        }
        let ok = RdkitEmbedExtraOptions::default()
            .with_rand_neg_eig(false)
            .with_optimizer_force_tol(1e-4)
            .with_basin_thresh(4.0);
        assert!(rdkit_embed_molecule_ext(&m, &o, &ok).is_ok());
    }

    fn assert_atoms(got: &[[f64; 3]], expected: &[(usize, [f64; 3])]) {
        for (atom, want) in expected {
            for k in 0..3 {
                assert!(
                    (got[*atom][k] - want[k]).abs() < 1e-4,
                    "atom {atom}: {:?} vs {want:?}",
                    got[*atom]
                );
            }
        }
    }

    #[test]
    fn bounds_matrix_scaling_and_cpci_match_rdkit_2026_09_3() {
        // RDKit 2026.09.3 (Linux x86-64), ETKDGv3 randomSeed=42 on
        // AddHs(OCCCCN); atoms 0 (O) and 5 (N).
        let m = mh("OCCCCN");
        let o = RdkitEmbedOptions::default();
        // SetBoundsMat(GetMoleculeBoundsMatrix(mh) with O..N set to
        // [2.8, 3.0], then DoTriangleSmoothing).
        let mut bounds = crate::rdkit_embed::rdkit_bounds_matrix(&m, true, false, true).unwrap();
        bounds[0][5] = 3.0;
        bounds[5][0] = 2.8;
        let mut smoothed = BoundsMatrix::from_raw(bounds.len(), bounds.concat());
        assert!(crate::rdkit_embed::triangle_smooth_bounds(
            &mut smoothed,
            0.0
        ));
        let n = bounds.len();
        let smoothed: Vec<Vec<f64>> = smoothed.raw().chunks(n).map(<[f64]>::to_vec).collect();
        let extra = RdkitEmbedExtraOptions::default().with_bounds_matrix(Some(smoothed));
        assert_atoms(
            &rdkit_embed_molecule_ext(&m, &o, &extra).unwrap(),
            &[
                (
                    0,
                    [0.9474116400242589, -0.12136134903819432, 1.4512357976034724],
                ),
                (
                    5,
                    [-2.2964313776007566, 0.6814874993324971, 0.2328325709835051],
                ),
            ],
        );
        // SetCPCI({(0, 5): -2.0}).
        let extra = RdkitEmbedExtraOptions::default().with_cpci(vec![(0, 5, -2.0)]);
        assert_atoms(
            &rdkit_embed_molecule_ext(&m, &o, &extra).unwrap(),
            &[
                (
                    0,
                    [
                        3.0682676203021644,
                        -0.05460637159596242,
                        -0.2781879395298422,
                    ],
                ),
                (
                    5,
                    [-2.746024599179747, 0.008096794309063616, 0.6931066559976065],
                ),
            ],
        );
        // boundsMatForceScaling = 5.
        let extra = RdkitEmbedExtraOptions::default().with_bounds_mat_force_scaling(5.0);
        assert_atoms(
            &rdkit_embed_molecule_ext(&m, &o, &extra).unwrap(),
            &[
                (
                    0,
                    [
                        3.1868463952597956,
                        -0.003582305101910559,
                        0.026188693982654183,
                    ],
                ),
                (
                    5,
                    [-2.83296104414707, -0.18578983005792873, 0.48696442258239175],
                ),
            ],
        );
    }

    #[test]
    fn bounds_matrix_and_cpci_input_errors() {
        let m = mh("OCCCCN");
        let o = RdkitEmbedOptions::default();
        let small = crate::rdkit_embed::rdkit_bounds_matrix(&mh("CC"), true, true, true).unwrap();
        let wrong_size = RdkitEmbedExtraOptions::default().with_bounds_matrix(Some(small));
        assert!(matches!(
            rdkit_embed_molecule_ext(&m, &o, &wrong_size),
            Err(RdkitEmbedError::RdkitException(message)) if message.contains("size of boundsMat")
        ));
        // RDKit ignores boundsMat for multi-fragment molecules.
        let salt = mh("CCO.Cl");
        let ignored = RdkitEmbedExtraOptions::default().with_bounds_matrix(Some(vec![vec![0.0]]));
        assert_eq!(
            rdkit_embed_molecule_ext(&salt, &o, &ignored).unwrap(),
            rdkit_embed_molecule(&salt, &o).unwrap()
        );
        for cpci in [
            vec![(0, 0, 1.0)],
            vec![(0, 5, f64::NAN)],
            vec![(0, 99, 1.0)],
        ] {
            let extra = RdkitEmbedExtraOptions::default().with_cpci(cpci);
            assert!(rdkit_embed_molecule_ext(&m, &o, &extra).is_err());
        }
        let duplicate = RdkitEmbedExtraOptions::default().with_cpci(vec![(0, 5, 1.0), (0, 5, 2.0)]);
        assert!(rdkit_embed_molecule_ext(&m, &o, &duplicate).is_err());
        let multi = RdkitEmbedExtraOptions::default().with_cpci(vec![(0, 2, 1.0)]);
        assert!(rdkit_embed_molecule_ext(&salt, &o, &multi).is_err());
        let v4 = RdkitEmbedOptions {
            et_version: 4,
            ..RdkitEmbedOptions::default()
        };
        let extra = RdkitEmbedExtraOptions::default().with_cpci(vec![(0, 5, 1.0)]);
        assert!(rdkit_embed_molecule_ext(&m, &v4, &extra).is_err());
        for extra in [
            RdkitEmbedExtraOptions::default().with_bounds_mat_force_scaling(f64::INFINITY),
            RdkitEmbedExtraOptions::default().with_bounds_matrix(Some(vec![vec![f64::NAN]])),
        ] {
            assert!(rdkit_embed_molecule_ext(&m, &o, &extra).is_err());
        }
    }
}
