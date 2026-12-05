//! Bounded, explicit retries of corrected-gradient conformer generation.
use super::{PreparedCorrectedEmbedding, RdkitEmbedError, RdkitEmbedOptions, conformer_seed};
use chematic_core::Molecule;

/// A corrected-gradient conformer and the seed that generated it.
#[derive(Clone, Debug, PartialEq)]
pub struct CorrectedEmbedding {
    /// Coordinates in the input molecule's atom order.
    pub coordinates: Vec<[f64; 3]>,
    /// Actual seed used to generate these coordinates.
    pub seed: i32,
    /// Number of seed attempts, including the successful attempt.
    pub attempts: usize,
}

/// Try up to `max_seeds` deterministic seeds using corrected gradients.
///
/// Seeds follow the existing ensemble schedule: positive seeds use `s, 2s,
/// 3s, ...`; seed zero uses `0, 2, 3, ...` to avoid the RNG's 0/1 alias.
/// `max_seeds` must be 1–16 and the full seed schedule must fit in `i32`.
/// Bounds and torsion data are prepared once. `Ok(None)` means no seed yielded
/// a conformer; input and setup errors remain errors. Each seed can consume
/// `options.max_iterations` attempts (or the default of ten per atom), so the
/// worst-case work scales with `max_seeds`. A different seed intentionally
/// changes the conformer; success does not establish experimental quality.
/// When chirality enforcement is disabled, stereo preservation is not checked.
pub fn etkdg_embed_corrected_with_retries(
    molecule: &Molecule,
    options: &RdkitEmbedOptions,
    max_seeds: usize,
) -> Result<Option<CorrectedEmbedding>, RdkitEmbedError> {
    if !(1..=16).contains(&max_seeds) {
        return Err(RdkitEmbedError::Unsupported(
            "max_seeds must be between 1 and 16".into(),
        ));
    }
    if options.random_seed < 0 {
        return Err(RdkitEmbedError::Unsupported(
            "randomSeed must be >= 0".into(),
        ));
    }
    conformer_seed(options.random_seed, max_seeds - 1)?;
    let prepared = PreparedCorrectedEmbedding::new(molecule, options)?;
    for index in 0..max_seeds {
        let seed = conformer_seed(options.random_seed, index)?;
        if let Some(coordinates) = prepared.embed(seed)? {
            return Ok(Some(CorrectedEmbedding {
                coordinates,
                seed,
                attempts: index + 1,
            }));
        }
    }
    Ok(None)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    #[cfg(all(target_os = "macos", target_arch = "aarch64"))]
    fn corrected_retry_exposes_seed_and_stops_at_first_success() {
        let mol = chematic_chem::add_hydrogens(
            &chematic_smiles::parse("COc1cc2c(cc1OC)C1C(=O)c3ccc4c(c3OC1CO2)C(C)(C)C=CO4").unwrap(),
        );
        let opts = RdkitEmbedOptions {
            random_seed: 42,
            max_iterations: 1,
            et_version: 4,
            ..Default::default()
        };
        assert!(
            etkdg_embed_corrected_with_retries(&mol, &opts, 1)
                .unwrap()
                .is_none()
        );
        let result = etkdg_embed_corrected_with_retries(&mol, &opts, 2)
            .unwrap()
            .unwrap();
        assert_eq!((result.seed, result.attempts), (84, 2));
        assert_eq!(
            Some(result.coordinates),
            PreparedCorrectedEmbedding::new(&mol, &opts)
                .unwrap()
                .embed(84)
                .unwrap()
        );
    }

    #[test]
    fn corrected_retry_validates_budget_and_seed_range() {
        let mol = chematic_chem::add_hydrogens(&chematic_smiles::parse("CCO").unwrap());
        let opts = RdkitEmbedOptions::default();
        let first = etkdg_embed_corrected_with_retries(&mol, &opts, 16)
            .unwrap()
            .unwrap();
        assert_eq!((first.seed, first.attempts), (42, 1));
        assert_eq!(
            first.coordinates,
            super::super::etkdg_embed_molecule_corrected(&mol, &opts).unwrap()
        );
        assert!(etkdg_embed_corrected_with_retries(&mol, &opts, 0).is_err());
        assert!(etkdg_embed_corrected_with_retries(&mol, &opts, 17).is_err());
        let overflow = RdkitEmbedOptions {
            random_seed: i32::MAX,
            ..opts.clone()
        };
        assert!(etkdg_embed_corrected_with_retries(&mol, &overflow, 2).is_err());
        let negative = RdkitEmbedOptions {
            random_seed: -1,
            ..opts
        };
        assert!(etkdg_embed_corrected_with_retries(&mol, &negative, 1).is_err());
    }

    #[test]
    #[cfg(all(target_os = "macos", target_arch = "aarch64"))]
    fn corrected_retry_skips_the_zero_one_rng_alias() {
        let mol = chematic_chem::add_hydrogens(
            &chematic_smiles::parse("CC(=O)NC1=CC(=CC(=C1)C)Br").unwrap(),
        );
        let opts = RdkitEmbedOptions {
            random_seed: 0,
            max_iterations: 1,
            et_version: 4,
            ..Default::default()
        };
        assert!(
            etkdg_embed_corrected_with_retries(&mol, &opts, 1)
                .unwrap()
                .is_none()
        );
        let recovered = etkdg_embed_corrected_with_retries(&mol, &opts, 2)
            .unwrap()
            .unwrap();
        assert_eq!((recovered.seed, recovered.attempts), (2, 2));
    }
}
