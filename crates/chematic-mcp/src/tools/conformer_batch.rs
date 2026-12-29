//! Bounded MCP access to the batch 3D ensemble generator.
use super::ToolCallError;
use chematic_3d::batch_v2::{SmilesBatchError, embed_smiles_batch_v2_with_symmetry_budget};
use chematic_3d::ensemble_v2::{
    ConformerDisposition, EnsembleTermination, EnsembleV2Config, SymmetrySearchBudget,
};
use chematic_3d::minimize::ForceFieldPolicy;
use chematic_3d::pipeline_v2::PipelineV2Config;
use chematic_core::AtomIdx;
use serde_json::{Value, json};

pub(super) fn run(args: &Value) -> Result<Value, ToolCallError> {
    // Schema validation occurs at the protocol boundary, but retain checks here
    // because internal callers can invoke the tool dispatcher directly.
    let rows = args
        .get("smiles")
        .and_then(Value::as_array)
        .ok_or_else(|| ToolCallError::invalid_args("smiles must be an array"))?;
    if rows.is_empty() || rows.len() > 16 {
        return Err(ToolCallError::invalid_args(
            "smiles must contain 1 to 16 entries",
        ));
    }
    let inputs: Vec<String> = rows
        .iter()
        .map(|v| {
            v.as_str()
                .filter(|s| !s.is_empty() && s.chars().count() <= 4096)
                .map(str::to_owned)
                .ok_or_else(|| {
                    ToolCallError::invalid_args("each SMILES must contain 1 to 4096 characters")
                })
        })
        .collect::<Result<_, _>>()?;
    let uint = |name: &str, default, min, max| -> Result<u64, ToolCallError> {
        let n = match args.get(name) {
            None => default,
            Some(v) => v
                .as_u64()
                .ok_or_else(|| ToolCallError::invalid_args(format!("{name} must be an integer")))?,
        };
        if !(min..=max).contains(&n) {
            return Err(ToolCallError::invalid_args(format!(
                "{name} outside allowed range"
            )));
        }
        Ok(n)
    };
    let count = uint("conformers", 1, 1, 10)? as usize;
    let threads = uint("threads", 1, 1, 4)? as usize;
    let budget = SymmetrySearchBudget {
        max_mappings: uint("max_symmetry_mappings", 10_000, 1, 1_000_000)? as usize,
        max_visits: uint("max_symmetry_visits", 1_000_000, 1, 100_000_000)?,
    };
    let seed = uint("seed", 42, 0, u32::MAX as u64)?;
    let (rms, policy, add_h) = execution_options(args)?;
    // Limit molecule size before invoking the ensemble generator, and isolate
    // malformed inputs. This is a parse limit, not a chemistry success claim.
    let limits = chematic_smiles::SmilesParseLimits {
        max_input_bytes: 4096,
        max_atoms: 128,
        max_bonds: 256,
    };
    let mut valid = Vec::new();
    let mut indices = Vec::new();
    let mut output: Vec<Option<Value>> = vec![None; inputs.len()];
    for (i, smiles) in inputs.iter().enumerate() {
        match chematic_smiles::parse_with_limits(smiles, &limits) {
            Ok(mol) if !add_h || chematic_chem::add_hydrogens(&mol).atom_count() <= 256 => {
                valid.push(smiles.clone());
                indices.push(i);
            }
            Ok(_) => {
                output[i] = Some(
                    json!({"smiles":smiles,"status":"error","stage":"hydrogens","error":"atom limit after hydrogen addition (256)"}),
                )
            }
            Err(e) => {
                output[i] = Some(
                    json!({"smiles":smiles,"status":"error","stage":"parse","error":e.to_string()}),
                )
            }
        }
    }
    let mut config = EnsembleV2Config::new(PipelineV2Config::minimal(policy), count, seed);
    config.rmsd_threshold = rms;
    let batch = embed_smiles_batch_v2_with_symmetry_budget(&valid, &config, threads, add_h, budget)
        .map_err(|e| ToolCallError::domain("BATCH_EXECUTOR", format!("batch executor: {e:?}")))?;
    for (i, result) in indices.into_iter().zip(batch) {
        let smiles = &inputs[i];
        let value = result_json(smiles, result);
        output[i] = Some(value);
    }
    let result = json!({"results":output.into_iter().map(|v|v.expect("each input has an outcome")).collect::<Vec<_>>()});
    // Modern envelopes carry the payload twice; reserve room for framing.
    if result.to_string().len() > 300_000 {
        return Err(ToolCallError::domain(
            "OUTPUT_LIMIT",
            "batch output exceeds 300,000 bytes; request fewer molecules or conformers",
        ));
    }
    Ok(result)
}

fn result_json(
    smiles: &str,
    result: Result<chematic_3d::EnsembleV2Result, SmilesBatchError>,
) -> Value {
    match result {
        Err(e) => {
            let (stage, message) = match e {
                SmilesBatchError::Parse(s) => ("parse", s),
                SmilesBatchError::AtomLimit => {
                    ("hydrogens", "atom limit after hydrogen addition".to_owned())
                }
                SmilesBatchError::Configuration(e) => ("configuration", e.to_string()),
                _ => ("unknown", "unknown batch error".to_owned()),
            };
            json!({"smiles":smiles,"status":"error","stage":stage,"error":message})
        }
        Ok(r) => {
            let mol = r.ensemble.mol();
            let symbols: Vec<_> = mol.atoms().map(|(_, a)| a.element.symbol()).collect();
            let coords: Vec<_> = (0..r.ensemble.conformer_count())
                .map(|i| {
                    let c = r.ensemble.get_conformer(i).expect("valid conformer index");
                    (0..mol.atom_count())
                        .map(|j| {
                            let p = c.get(AtomIdx(j as u32));
                            [p.x, p.y, p.z]
                        })
                        .collect::<Vec<_>>()
                })
                .collect();
            let attempts:Vec<_>=r.attempts.iter().map(|a| match &a.outcome {
                    Ok(s) => {
                        let disposition=match &s.disposition {
                            ConformerDisposition::Kept{conformer_index} => json!({"kind":"kept","conformer_index":conformer_index}),
                            ConformerDisposition::PrunedAsDuplicate{representative_attempt_index,rmsd,symmetric} => json!({"kind":"pruned","representative_attempt_index":representative_attempt_index,"rmsd":rmsd,"symmetric":symmetric}),
                            other => json!({"kind":"unknown","detail":format!("{other:?}")}),
                        };
                        json!({"attempt_index":a.attempt_index,"seed":a.seed,"status":"success","energy":s.energy,"force_field":s.actual_force_field_used.as_str(),"fallback_reason":s.fallback_reason.as_ref().map(|e|format!("{e:?}")),"disposition":disposition})
                    }
                    Err(e) => json!({"attempt_index":a.attempt_index,"seed":a.seed,"status":"failure","stage":format!("{:?}",e.stage),"reason":format!("{:?}",e.cause)}),
                }).collect();
            let termination = match r.termination {
                EnsembleTermination::Completed => "completed",
                EnsembleTermination::TimedOut => "timed_out",
                _ => "unknown",
            };
            json!({"smiles":smiles,"status":if coords.is_empty(){"no_conformers"}else{"ok"},"atom_symbols":symbols,"conformers_angstrom":coords,"attempts":attempts,"termination":termination,"mixed_force_field":r.mixed_force_field})
        }
    }
}

fn execution_options(args: &Value) -> Result<(f64, ForceFieldPolicy, bool), ToolCallError> {
    let rms = match args.get("prune_rms") {
        None => 0.5,
        Some(v) => v
            .as_f64()
            .ok_or_else(|| ToolCallError::invalid_args("prune_rms must be a number"))?,
    };
    if !rms.is_finite() || !(0.0..=10.0).contains(&rms) {
        return Err(ToolCallError::invalid_args("prune_rms must be 0..=10"));
    }
    let policy = match args.get("optimize") {
        None => ForceFieldPolicy::None,
        Some(v) => match v.as_str() {
            Some("none") => ForceFieldPolicy::None,
            Some("mmff94") => ForceFieldPolicy::Mmff94BondAngleStrict,
            Some("uff") => ForceFieldPolicy::UffOnly,
            Some("mmff94_uff_fallback") => ForceFieldPolicy::Mmff94WithUffFallback,
            _ => return Err(ToolCallError::invalid_args("unknown optimize policy")),
        },
    };
    let add_h = match args.get("add_hydrogens") {
        None => true,
        Some(v) => v
            .as_bool()
            .ok_or_else(|| ToolCallError::invalid_args("add_hydrogens must be boolean"))?,
    };
    Ok((rms, policy, add_h))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn validates_options_and_keeps_failed_rows_aligned() {
        for value in [
            json!({}),
            json!({"smiles": []}),
            json!({"smiles": [null]}),
            json!({"smiles": [""]}),
            json!({"smiles": ["C"], "conformers": 0}),
            json!({"smiles": ["C"], "threads": 5}),
            json!({"smiles": ["C"], "seed": -1}),
            json!({"smiles": ["C"], "max_symmetry_visits": 0}),
            json!({"smiles": ["C"], "prune_rms": -1.0}),
            json!({"smiles": ["C"], "optimize": "invalid"}),
            json!({"smiles": ["C"], "add_hydrogens": "yes"}),
        ] {
            assert!(run(&value).is_err(), "{value}");
        }
        let output = run(&json!({"smiles": ["C1", "C"], "conformers": 1})).unwrap();
        let rows = output["results"].as_array().unwrap();
        assert_eq!(rows.len(), 2);
        assert_eq!(rows[0]["smiles"], "C1");
        assert_eq!(rows[0]["status"], "error");
        assert_eq!(rows[0]["stage"], "parse");
        assert_eq!(rows[1]["smiles"], "C");
        assert_eq!(rows[1]["status"], "ok");
        assert_eq!(rows[1]["atom_symbols"].as_array().unwrap().len(), 5);
    }

    #[test]
    fn reports_hydrogen_limit_and_batch_row_errors() {
        let oversized = "C".repeat(100);
        let out = run(&json!({"smiles": [oversized]})).unwrap();
        assert_eq!(out["results"][0]["status"], "error");
        assert_eq!(out["results"][0]["stage"], "hydrogens");
        assert!(out["results"][0]["error"].as_str().unwrap().contains("256"));
        let parse = result_json("bad", Err(SmilesBatchError::Parse("bad input".into())));
        assert_eq!(parse["stage"], "parse");
        assert_eq!(parse["error"], "bad input");
        let atom_limit = result_json("C", Err(SmilesBatchError::AtomLimit));
        assert_eq!(atom_limit["stage"], "hydrogens");
    }

    #[test]
    fn accepts_all_force_field_options_and_rejects_out_of_range_numbers() {
        for policy in ["none", "mmff94", "uff", "mmff94_uff_fallback"] {
            assert!(execution_options(&json!({"optimize": policy})).is_ok());
        }
        for args in [
            json!({"prune_rms": 10.1}),
            json!({"prune_rms": "bad"}),
            json!({"add_hydrogens": null}),
            json!({"optimize": null}),
        ] {
            assert!(execution_options(&args).is_err(), "{args}");
        }
    }
}
