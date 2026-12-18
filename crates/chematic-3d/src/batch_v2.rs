//! Parallel conformer generation across independent molecules.

use crate::ensemble_v2::{
    EnsembleV2Config, EnsembleV2ConfigError, EnsembleV2Result, embed_ensemble_v2,
};
use chematic_core::Molecule;
#[cfg(not(all(target_arch = "wasm32", target_os = "unknown")))]
use rayon::prelude::*;

/// Errors constructing the batch executor. Per-molecule outcomes are returned separately.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum BatchError {
    ZeroThreads,
    ThreadsUnavailable,
    ThreadPool(String),
}

/// Generate one ensemble per molecule, preserving input order and per-molecule
/// diagnostics. Each molecule uses the supplied seed and its attempts run
/// sequentially, so scheduling does not change results when timeouts are off.
/// A timeout is measured separately for each molecule and is inherently
/// dependent on wall-clock scheduling. The executor owns at most `threads`
/// workers and does not use Rayon's global thread pool.
pub fn embed_batch_v2(
    molecules: &[Molecule],
    config: &EnsembleV2Config,
    threads: usize,
) -> Result<Vec<Result<EnsembleV2Result, EnsembleV2ConfigError>>, BatchError> {
    if threads == 0 {
        return Err(BatchError::ZeroThreads);
    }
    #[cfg(all(target_arch = "wasm32", target_os = "unknown"))]
    {
        if threads != 1 {
            return Err(BatchError::ThreadsUnavailable);
        }
        Ok(molecules
            .iter()
            .map(|mol| embed_ensemble_v2(mol, config))
            .collect())
    }
    #[cfg(not(all(target_arch = "wasm32", target_os = "unknown")))]
    {
        if threads == 1 {
            return Ok(molecules
                .iter()
                .map(|mol| embed_ensemble_v2(mol, config))
                .collect());
        }
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .map_err(|e| BatchError::ThreadPool(e.to_string()))?;
        Ok(pool.install(|| {
            molecules
                .par_iter()
                .map(|mol| embed_ensemble_v2(mol, config))
                .collect()
        }))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::minimize::ForceFieldPolicy;
    use crate::pipeline_v2::PipelineV2Config;
    use chematic_core::AtomIdx;
    use chematic_smiles::parse;

    #[test]
    fn batch_order_and_coordinates_match_serial() {
        let molecules: Vec<_> = ["CCO", "CCC", "C1CCCCC1"]
            .iter()
            .map(|s| parse(s).unwrap())
            .collect();
        let config =
            EnsembleV2Config::new(PipelineV2Config::minimal(ForceFieldPolicy::None), 2, 42);
        let serial = embed_batch_v2(&molecules, &config, 1).unwrap();
        let parallel = embed_batch_v2(&molecules, &config, 2).unwrap();
        for ((mol, a), b) in molecules.iter().zip(serial).zip(parallel) {
            let a = a.unwrap();
            let b = b.unwrap();
            assert!(a.ensemble.conformer_count() > 0);
            assert_eq!(a.ensemble.conformer_count(), b.ensemble.conformer_count());
            for i in 0..a.ensemble.conformer_count() {
                for atom in 0..mol.atom_count() {
                    assert_eq!(
                        a.ensemble
                            .get_conformer(i)
                            .unwrap()
                            .get(AtomIdx(atom as u32)),
                        b.ensemble
                            .get_conformer(i)
                            .unwrap()
                            .get(AtomIdx(atom as u32))
                    );
                }
            }
            assert_eq!(a.attempts.len(), 2);
        }
    }

    #[test]
    fn reports_config_errors_for_each_molecule_and_rejects_zero_threads() {
        let molecules = vec![parse("CC").unwrap(), parse("O").unwrap()];
        let mut config =
            EnsembleV2Config::new(PipelineV2Config::minimal(ForceFieldPolicy::None), 1, 42);
        config.rmsd_threshold = -1.0;
        assert!(matches!(
            embed_batch_v2(&molecules, &config, 0),
            Err(BatchError::ZeroThreads)
        ));
        assert!(
            embed_batch_v2(&molecules, &config, 2)
                .unwrap()
                .iter()
                .all(Result::is_err)
        );
    }
}
