//! Parallel conformer generation across independent molecules.

use crate::ensemble_v2::{
    EnsembleV2Config, EnsembleV2ConfigError, EnsembleV2Result, SymmetrySearchBudget,
    embed_ensemble_v2_with_symmetry_budget,
};
use chematic_core::Molecule;
#[cfg(not(all(target_arch = "wasm32", target_os = "unknown")))]
use rayon::prelude::*;

/// Errors constructing the batch executor. Per-molecule outcomes are returned separately.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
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
    embed_batch_v2_with_symmetry_budget(molecules, config, threads, SymmetrySearchBudget::default())
}

/// Batch generation with an explicit streaming symmetry budget per comparison.
pub fn embed_batch_v2_with_symmetry_budget(
    molecules: &[Molecule],
    config: &EnsembleV2Config,
    threads: usize,
    budget: SymmetrySearchBudget,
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
            .map(|mol| embed_ensemble_v2_with_symmetry_budget(mol, config, budget))
            .collect())
    }
    #[cfg(not(all(target_arch = "wasm32", target_os = "unknown")))]
    {
        if threads == 1 {
            return Ok(molecules
                .iter()
                .map(|mol| embed_ensemble_v2_with_symmetry_budget(mol, config, budget))
                .collect());
        }
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .map_err(|e| BatchError::ThreadPool(e.to_string()))?;
        Ok(pool.install(|| {
            molecules
                .par_iter()
                .map(|mol| embed_ensemble_v2_with_symmetry_budget(mol, config, budget))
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

/// Per-input failure before or during ensemble configuration.
#[derive(Debug)]
#[non_exhaustive]
pub enum SmilesBatchError {
    Parse(String),
    AtomLimit,
    Configuration(EnsembleV2ConfigError),
}

/// Parse SMILES and generate ensembles for valid inputs. Results remain in
/// input order, including errors. When requested, explicit hydrogens are
/// appended by `chematic_chem::add_hydrogens`; the resulting ensemble carries
/// that atom order. Each input is limited to 100,000 bytes, 10,000 atoms and
/// 20,000 bonds before hydrogen addition, and 10,000 atoms afterwards.
pub fn embed_smiles_batch_v2(
    inputs: &[String],
    config: &EnsembleV2Config,
    threads: usize,
    add_hydrogens: bool,
) -> Result<Vec<Result<EnsembleV2Result, SmilesBatchError>>, BatchError> {
    embed_smiles_batch_v2_with_symmetry_budget(
        inputs,
        config,
        threads,
        add_hydrogens,
        SymmetrySearchBudget::default(),
    )
}

/// SMILES batch generation with an explicit streaming symmetry budget.
pub fn embed_smiles_batch_v2_with_symmetry_budget(
    inputs: &[String],
    config: &EnsembleV2Config,
    threads: usize,
    add_hydrogens: bool,
    budget: SymmetrySearchBudget,
) -> Result<Vec<Result<EnsembleV2Result, SmilesBatchError>>, BatchError> {
    if threads == 0 {
        return Err(BatchError::ZeroThreads);
    }
    #[cfg(all(target_arch = "wasm32", target_os = "unknown"))]
    if threads != 1 {
        return Err(BatchError::ThreadsUnavailable);
    }
    let limits = chematic_smiles::SmilesParseLimits {
        max_input_bytes: 100_000,
        max_atoms: 10_000,
        max_bonds: 20_000,
    };
    let mut molecules = Vec::with_capacity(inputs.len());
    let parsed: Vec<_> = inputs
        .iter()
        .map(|text| {
            let mol = chematic_smiles::parse_with_limits(text, &limits)
                .map_err(|e| SmilesBatchError::Parse(e.to_string()))?;
            let mol = if add_hydrogens {
                chematic_chem::add_hydrogens(&mol)
            } else {
                mol
            };
            if mol.atom_count() > 10_000 {
                return Err(SmilesBatchError::AtomLimit);
            }
            molecules.push(mol);
            Ok(())
        })
        .collect();
    let mut results =
        embed_batch_v2_with_symmetry_budget(&molecules, config, threads, budget)?.into_iter();
    Ok(parsed
        .into_iter()
        .map(|entry| match entry {
            Ok(_) => results
                .next()
                .expect("one result per parsed molecule")
                .map_err(SmilesBatchError::Configuration),
            Err(error) => Err(error),
        })
        .collect())
}

#[cfg(test)]
mod smiles_batch_tests {
    use super::*;
    use crate::{minimize::ForceFieldPolicy, pipeline_v2::PipelineV2Config};
    #[test]
    fn preserves_input_order_and_isolates_parse_errors() {
        let input = vec!["CCO".to_owned(), "C1CC".to_owned(), "O".to_owned()];
        let config =
            EnsembleV2Config::new(PipelineV2Config::minimal(ForceFieldPolicy::None), 1, 42);
        let out = embed_smiles_batch_v2(&input, &config, 2, true).unwrap();
        assert_eq!(out.len(), 3);
        assert_eq!(out[0].as_ref().unwrap().ensemble.mol().atom_count(), 9);
        assert!(matches!(&out[1], Err(SmilesBatchError::Parse(_))));
        assert_eq!(out[2].as_ref().unwrap().ensemble.mol().atom_count(), 3);
        assert!(matches!(
            embed_smiles_batch_v2(&input, &config, 0, true),
            Err(BatchError::ZeroThreads)
        ));
    }

    #[test]
    fn interleaved_failures_and_configuration_errors_keep_their_positions() {
        let input = ["C1CC", "O", "C1CC", "CCO", "C1CC"]
            .into_iter()
            .map(str::to_owned)
            .collect::<Vec<_>>();
        let mut config =
            EnsembleV2Config::new(PipelineV2Config::minimal(ForceFieldPolicy::None), 1, 42);
        config.rmsd_threshold = -1.0;
        let out = embed_smiles_batch_v2(&input, &config, 2, true).unwrap();
        assert_eq!(out.len(), input.len());
        for (i, item) in out.iter().enumerate() {
            if i == 1 || i == 3 {
                assert!(matches!(item, Err(SmilesBatchError::Configuration(_))));
            } else {
                assert!(matches!(item, Err(SmilesBatchError::Parse(_))));
            }
        }
        assert!(
            embed_smiles_batch_v2(&[], &config, 1, true)
                .unwrap()
                .is_empty()
        );
        assert!(matches!(
            embed_smiles_batch_v2(&input, &config, 0, true),
            Err(BatchError::ZeroThreads)
        ));
    }
}
