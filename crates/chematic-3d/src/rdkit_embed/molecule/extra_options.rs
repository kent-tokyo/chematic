//! RDKit `EmbedParameters` fields beyond [`RdkitEmbedOptions`]:
//! `useRandomCoords`, `boxSizeMult`, `randNegEig`, `optimizerForceTol` and
//! `basinThresh`.

#[cfg(not(all(target_arch = "wasm32", target_os = "unknown")))]
use rayon::prelude::*;

use super::ensemble_seed::conformer_seed;
use super::{
    Molecule, PreparedFragment, RdkitEmbedError, RdkitEmbedOptions, embed_prepared_fragment_ext,
    prepare_fragments, validate_options,
};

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
}

impl Default for RdkitEmbedExtraOptions {
    fn default() -> Self {
        Self {
            use_random_coords: false,
            box_size_mult: 2.0,
            rand_neg_eig: true,
            optimizer_force_tol: 1e-3,
            basin_thresh: 5.0,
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

    /// Random-coordinate box edge length (Å), RDKit's `boxSize`.
    pub(crate) fn box_size(&self) -> f64 {
        if self.box_size_mult > 0.0 {
            5.0 * self.box_size_mult
        } else {
            -self.box_size_mult
        }
    }

    fn validate(&self) -> Result<(), RdkitEmbedError> {
        if !self.box_size_mult.is_finite() || self.box_size_mult == 0.0 {
            return Err(RdkitEmbedError::RdkitException(
                "bad boxSize: boxSizeMult must be finite and non-zero".into(),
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
        Ok(())
    }
}

fn embed_fragments(
    prepared: &[PreparedFragment],
    o: &RdkitEmbedOptions,
    extra: &RdkitEmbedExtraOptions,
    seed: i32,
) -> Result<Vec<[f64; 3]>, RdkitEmbedError> {
    let atom_count = prepared
        .iter()
        .flat_map(|fragment| fragment.source_atoms.iter())
        .copied()
        .max()
        .map_or(0, |atom| atom + 1);
    let mut out = vec![[0.0; 3]; atom_count];
    for fragment in prepared {
        let xyz = embed_prepared_fragment_ext(fragment, o, extra, seed, false, false)?;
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
    validate_options(mh, o)?;
    extra.validate()?;
    embed_fragments(&prepare_fragments(mh, o)?, o, extra, o.random_seed)
}

/// [`super::rdkit_embed_multiple_confs`] with the [`RdkitEmbedExtraOptions`]
/// fields (`EmbedMultipleConfs(mh, numConfs, params)`). Seeds and the
/// handling of failed attempts are those of `rdkit_embed_multiple_confs`.
pub fn rdkit_embed_multiple_confs_ext(
    mh: &Molecule,
    num_confs: usize,
    o: &RdkitEmbedOptions,
    extra: &RdkitEmbedExtraOptions,
) -> Result<Vec<Vec<[f64; 3]>>, RdkitEmbedError> {
    validate_options(mh, o)?;
    extra.validate()?;
    if num_confs == 0 {
        return Ok(Vec::new());
    }
    let prepared = match prepare_fragments(mh, o) {
        Ok(prepared) => prepared,
        Err(RdkitEmbedError::Failed) => return Ok(Vec::new()),
        Err(error) => return Err(error),
    };
    conformer_seed(o.random_seed, num_confs - 1)?;
    let attempt = |index: usize| -> Result<Option<Vec<[f64; 3]>>, RdkitEmbedError> {
        let seed = conformer_seed(o.random_seed, index)?;
        match embed_fragments(&prepared, o, extra, seed) {
            Ok(coords) => Ok(Some(coords)),
            Err(RdkitEmbedError::Failed) => Ok(None),
            Err(error) => Err(error),
        }
    };
    #[cfg(not(all(target_arch = "wasm32", target_os = "unknown")))]
    let attempts: Vec<_> = (0..num_confs).into_par_iter().map(attempt).collect();
    #[cfg(all(target_arch = "wasm32", target_os = "unknown"))]
    let attempts: Vec<_> = (0..num_confs).map(attempt).collect();
    let mut conformers = Vec::with_capacity(num_confs);
    for attempt in attempts {
        if let Some(coords) = attempt? {
            conformers.push(coords);
        }
    }
    Ok(conformers)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rdkit_embed::rdkit_embed_molecule;

    fn mh(smiles: &str) -> Molecule {
        chematic_chem::add_hydrogens(&chematic_smiles::parse(smiles).unwrap())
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
        // RDKit 2026.09.3 (Linux x86-64): EmbedMolecule(AddHs(m), ETKDGv3 with
        // randomSeed=42, useRandomCoords=True) for C[C@H](O)CC#N.
        let expected = [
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
}
