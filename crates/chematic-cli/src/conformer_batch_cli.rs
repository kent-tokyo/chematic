//! Bounded JSON interface to the molecule-batch conformer pipeline.
use std::path::PathBuf;

use chematic_3d::batch_v2::{SmilesBatchError, embed_smiles_batch_v2_with_symmetry_budget};
use chematic_3d::ensemble_v2::{
    ConformerDisposition, EnsembleTermination, EnsembleV2Config, SymmetrySearchBudget,
};
use chematic_3d::minimize::ForceFieldPolicy;
use chematic_3d::pipeline_v2::PipelineV2Config;
use chematic_core::AtomIdx;
use clap::{Args, ValueEnum};
use serde_json::{Value, json};

#[derive(Clone, Copy, Debug, ValueEnum)]
enum Optimize {
    None,
    Mmff94,
    Uff,
    Mmff94UffFallback,
}

#[derive(Args, Debug)]
pub(super) struct Options {
    /// JSON array of SMILES strings; stdin when omitted.
    #[arg(short, long)]
    input: Option<PathBuf>,
    /// Output JSON path; stdout when omitted.
    #[arg(short, long)]
    output: Option<PathBuf>,
    /// Number of generation attempts per input (1–100).
    #[arg(long, default_value_t = 20)]
    conformers: usize,
    /// Molecule-level worker count (1–64).
    #[arg(long, default_value_t = 1)]
    threads: usize,
    /// Base seed reused for each molecule; attempt seeds are derived from it.
    #[arg(long, default_value_t = 42)]
    seed: u64,
    /// Force-field policy; default leaves structures unoptimized.
    #[arg(long, value_enum, default_value_t = Optimize::None)]
    optimize: Optimize,
    /// Symmetry-aware duplicate threshold in angstroms; zero disables pruning.
    #[arg(long, default_value_t = 0.5)]
    prune_rms: f64,
    /// Maximum mappings examined per streaming symmetry comparison.
    #[arg(long, default_value_t = 10_000)]
    max_symmetry_mappings: usize,
    /// Maximum VF2 visits per streaming symmetry comparison.
    #[arg(long, default_value_t = 1_000_000)]
    max_symmetry_visits: u64,
    /// Do not append explicit hydrogens before generating coordinates.
    #[arg(long)]
    no_add_hydrogens: bool,
}

pub(super) fn run(o: Options) -> Result<(), String> {
    if !(1..=100).contains(&o.conformers) || !(1..=64).contains(&o.threads) {
        return Err("--conformers must be 1..=100 and --threads 1..=64".into());
    }
    if !o.prune_rms.is_finite() || o.prune_rms < 0.0 {
        return Err("--prune-rms must be finite and nonnegative".into());
    }
    let budget = SymmetrySearchBudget {
        max_mappings: o.max_symmetry_mappings,
        max_visits: o.max_symmetry_visits,
    }
    .validate()
    .map_err(|e| e.to_string())?;
    let text = super::read_limited_input(o.input.as_ref(), 16 * 1024 * 1024)?;
    let smiles: Vec<String> = serde_json::from_str(&text)
        .map_err(|e| format!("expected JSON array of SMILES strings: {e}"))?;
    if smiles.len() > 1_000 || smiles.len().saturating_mul(o.conformers) > 2_000 {
        return Err("batch exceeds 1,000 inputs or 2,000 total attempts".into());
    }
    let policy = match o.optimize {
        Optimize::None => ForceFieldPolicy::None,
        Optimize::Mmff94 => ForceFieldPolicy::Mmff94BondAngleStrict,
        Optimize::Uff => ForceFieldPolicy::UffOnly,
        Optimize::Mmff94UffFallback => ForceFieldPolicy::Mmff94WithUffFallback,
    };
    let mut config = EnsembleV2Config::new(PipelineV2Config::minimal(policy), o.conformers, o.seed);
    config.rmsd_threshold = o.prune_rms;
    let results = embed_smiles_batch_v2_with_symmetry_budget(
        &smiles,
        &config,
        o.threads,
        !o.no_add_hydrogens,
        budget,
    )
    .map_err(|e| format!("batch executor: {e:?}"))?;
    let mut entries = Vec::with_capacity(results.len());
    for (smiles, result) in smiles.into_iter().zip(results) {
        let value = match result {
            Err(error) => {
                let (stage, message) = match error {
                    SmilesBatchError::Parse(message) => ("parse", message),
                    SmilesBatchError::AtomLimit => {
                        ("hydrogens", "atom limit after hydrogen addition".into())
                    }
                    SmilesBatchError::Configuration(error) => ("configuration", error.to_string()),
                    _ => ("unknown", "unknown batch error".into()),
                };
                json!({"smiles":smiles,"status":"error","stage":stage,"error":message})
            }
            Ok(result) => {
                let mol = result.ensemble.mol();
                let symbols: Vec<_> = mol.atoms().map(|(_, a)| a.element.symbol()).collect();
                let conformers: Vec<_> = (0..result.ensemble.conformer_count())
                    .map(|i| {
                        let coords = result
                            .ensemble
                            .get_conformer(i)
                            .expect("valid conformer index");
                        (0..mol.atom_count())
                            .map(|j| {
                                let p = coords.get(AtomIdx(j as u32));
                                [p.x, p.y, p.z]
                            })
                            .collect::<Vec<_>>()
                    })
                    .collect();
                let attempts: Vec<Value> = result.attempts.iter().map(|a| match &a.outcome {
                    Ok(success) => {
                        let disposition = match &success.disposition {
                            ConformerDisposition::Kept { conformer_index } => json!({"kind":"kept", "conformer_index":conformer_index}),
                            ConformerDisposition::PrunedAsDuplicate { representative_attempt_index, rmsd, symmetric } => json!({"kind":"pruned", "representative_attempt_index":representative_attempt_index, "rmsd":rmsd, "symmetric":symmetric}),
                            other => json!({"kind":"unknown", "detail":format!("{other:?}")}),
                        };
                        json!({"attempt_index":a.attempt_index,"seed":a.seed,"status":"success", "energy":success.energy,"force_field":success.actual_force_field_used.as_str(),"fallback_reason":success.fallback_reason.as_ref().map(|v|format!("{v:?}")),"disposition":disposition})
                    }
                    Err(failure) => json!({"attempt_index":a.attempt_index,"seed":a.seed,"status":"failure","stage":format!("{:?}",failure.stage),"reason":format!("{:?}",failure.cause)}),
                }).collect();
                let termination = match result.termination {
                    EnsembleTermination::Completed => "completed",
                    EnsembleTermination::TimedOut => "timed_out",
                    _ => "unknown",
                };
                json!({"smiles":smiles,"status":if conformers.is_empty(){"no_conformers"}else{"ok"},"atom_symbols":symbols,"conformers_angstrom":conformers,"attempts":attempts,"termination":termination,"mixed_force_field":result.mixed_force_field})
            }
        };
        entries.push(value);
    }
    let bytes = serde_json::to_vec(&json!({"results":entries}))
        .map_err(|e| format!("could not encode output: {e}"))?;
    if bytes.len() > super::MAX_OUTPUT_BYTES {
        return Err("batch output exceeds 64 MiB; use a smaller batch".into());
    }
    super::hub_cli::write_output_bytes(o.output.as_ref(), &bytes)
}
