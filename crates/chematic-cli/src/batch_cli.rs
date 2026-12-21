//! Line-oriented `batch` subcommands and their shared manifest.

use super::*;

pub(super) fn batch_lines<'a>(text: &'a str, limits: &BatchLimits) -> Result<Vec<&'a str>, String> {
    if text.len() > limits.max_input_bytes {
        return Err(format!(
            "batch input exceeds --max-input-bytes ({})",
            limits.max_input_bytes
        ));
    }
    let mut lines = Vec::new();
    for line in text.lines() {
        if line.len() > limits.max_line_bytes {
            return Err(format!(
                "batch line exceeds --max-line-bytes ({})",
                limits.max_line_bytes
            ));
        }
        let line = line.trim();
        if !line.is_empty() && !line.starts_with('#') {
            if lines.len() == limits.max_records {
                return Err(format!(
                    "batch input exceeds --max-records ({})",
                    limits.max_records
                ));
            }
            lines.push(line);
        }
    }
    Ok(lines)
}

/// Add the stable envelope shared by every line-oriented batch command.
///
/// Records remain in input order and operation-specific fields remain at the
/// top level for backwards compatibility. The envelope makes a partial-result
/// manifest explicit: callers can persist the operation, applied limits, and
/// completion status without inferring them from record counts.
pub(super) fn add_batch_manifest(
    value: &mut serde_json::Value,
    operation: &str,
    limits: &BatchLimits,
) {
    let Some(object) = value.as_object_mut() else {
        return;
    };
    object.insert("schema_version".to_string(), serde_json::json!(1));
    object.insert("operation".to_string(), serde_json::json!(operation));
    object.insert("status".to_string(), serde_json::json!("complete"));
    object.insert(
        "limits".to_string(),
        serde_json::json!({
            "max_input_bytes": limits.max_input_bytes,
            "max_records": limits.max_records,
            "max_line_bytes": limits.max_line_bytes,
        }),
    );
    if let Some(record_count) = object
        .get("records")
        .and_then(serde_json::Value::as_array)
        .map(Vec::len)
    {
        object.insert("record_count".to_string(), serde_json::json!(record_count));
        object.insert("input_count".to_string(), serde_json::json!(record_count));
    }
    // Keep the original valid_count/error_count fields for compatibility,
    // while exposing the shared BatchResult accounting names for callers that
    // need to prove every input has a terminal outcome.
    if let (Some(accepted), Some(rejected)) = (
        object
            .get("valid_count")
            .and_then(serde_json::Value::as_u64),
        object
            .get("error_count")
            .and_then(serde_json::Value::as_u64),
    ) {
        object.insert("accepted_count".to_string(), serde_json::json!(accepted));
        object.insert("rejected_count".to_string(), serde_json::json!(rejected));
        object.insert("refused_count".to_string(), serde_json::json!(0));
        object.insert("skipped_count".to_string(), serde_json::json!(0));
        object.insert(
            "all_succeeded".to_string(),
            serde_json::json!(rejected == 0),
        );
    }
}

/// Run `run` over every input line, keeping input order. Each record carries the
/// line under `input_key` and either its parsed JSON under `value_key` or an
/// `error`. Returns the records and the number that succeeded.
fn batch_records(
    lines: &[&str],
    input_key: &str,
    value_key: &str,
    run: impl Fn(&str) -> Result<String, String>,
) -> (Vec<serde_json::Value>, usize) {
    let mut records = Vec::with_capacity(lines.len());
    let mut valid_count = 0usize;
    for (input_index, line) in lines.iter().enumerate() {
        let (value, error) = match run(line).and_then(|json| {
            serde_json::from_str::<serde_json::Value>(&json).map_err(|e| e.to_string())
        }) {
            Ok(value) => {
                valid_count += 1;
                (value, serde_json::Value::Null)
            }
            Err(error) => (serde_json::Value::Null, serde_json::Value::String(error)),
        };
        records.push(serde_json::json!({
            "input_index": input_index,
            input_key: line,
            value_key: value,
            "error": error,
        }));
    }
    (records, valid_count)
}

pub(super) fn batch_report_json(text: &str, limits: &BatchLimits) -> Result<String, String> {
    let smiles = batch_lines(text, limits)?;
    let refs: Vec<&str> = smiles.clone();
    let mut report = serde_json::to_value(chematic_chem::screen_smiles(&refs))
        .map_err(|e| format!("serialize batch report: {e}"))?;
    add_batch_manifest(&mut report, "report", limits);
    serde_json::to_string(&report).map_err(|e| format!("serialize batch report: {e}"))
}

pub(super) fn batch_descriptors_json(text: &str, limits: &BatchLimits) -> Result<String, String> {
    let smiles = batch_lines(text, limits)?;
    let (records, valid_count) = batch_records(&smiles, "input_smiles", "descriptors", |input| {
        descriptors_json(input)
    });
    let mut output = serde_json::json!({
        "records": records,
        "valid_count": valid_count,
        "error_count": smiles.len() - valid_count,
    });
    add_batch_manifest(&mut output, "descriptors", limits);
    Ok(output.to_string())
}

/// Canonicalize a bounded line-delimited SMILES batch without descriptor work.
///
/// Every accepted or rejected input remains in input order, so callers can use
/// it for identity and invariance checks without silently dropping an invalid
/// molecule or paying for unrelated descriptor calculations.
pub(super) fn batch_canonicalize_json(text: &str, limits: &BatchLimits) -> Result<String, String> {
    let smiles = batch_lines(text, limits)?;
    let canonicalizer = chematic_smiles::SmilesBatchCanonicalizer::default();
    let result = canonicalizer.canonicalize_with_result(smiles.iter());
    let mut records = Vec::with_capacity(result.input_count);
    for record in result.records {
        match record.result {
            chematic_smiles::BatchCanonicalization::Accepted { canonical_smiles } => {
                records.push(serde_json::json!({
                    "input_index": record.input_index,
                    "input_smiles": record.input,
                    "status": "accepted",
                    "canonical_smiles": canonical_smiles,
                    "error": null,
                    "error_stage": null,
                }));
            }
            chematic_smiles::BatchCanonicalization::Rejected { error } => {
                records.push(serde_json::json!({
                    "input_index": record.input_index,
                    "input_smiles": record.input,
                    "status": "rejected",
                    "canonical_smiles": null,
                    "error": error,
                    "error_stage": "parse",
                }));
            }
        }
    }
    let mut output = serde_json::json!({
        "records": records,
        "valid_count": result.accepted_count,
        "error_count": result.rejected_count,
    });
    add_batch_manifest(&mut output, "canonicalize", limits);
    Ok(output.to_string())
}

pub(super) fn batch_fingerprints_json(
    text: &str,
    algorithm: &str,
    limits: &BatchLimits,
) -> Result<String, String> {
    let smiles = batch_lines(text, limits)?;
    let (records, valid_count) = batch_records(&smiles, "input_smiles", "fingerprint", |input| {
        fingerprint_json(input, algorithm)
    });
    let mut output = serde_json::json!({
        "algorithm": algorithm.to_ascii_lowercase(),
        "records": records,
        "valid_count": valid_count,
        "error_count": smiles.len() - valid_count,
    });
    add_batch_manifest(&mut output, "fingerprints", limits);
    Ok(output.to_string())
}

pub(super) fn batch_standardize_json(
    text: &str,
    largest_fragment_only: bool,
    limits: &BatchLimits,
) -> Result<String, String> {
    let smiles = batch_lines(text, limits)?;
    let (records, valid_count) =
        batch_records(&smiles, "input_smiles", "standardization", |input| {
            standardize_json(input, largest_fragment_only)
        });
    let mut output = serde_json::json!({
        "records": records,
        "valid_count": valid_count,
        "error_count": smiles.len() - valid_count,
    });
    add_batch_manifest(&mut output, "standardize", limits);
    Ok(output.to_string())
}

pub(super) fn batch_similarity_json(
    text: &str,
    algorithm: &str,
    limits: &BatchLimits,
) -> Result<String, String> {
    let lines = batch_lines(text, limits)?;
    let (records, valid_count) = batch_records(&lines, "input", "similarity", |input| {
        let (smiles_a, smiles_b) = input
            .split_once('\t')
            .ok_or_else(|| "expected SMILES_A<TAB>SMILES_B".to_string())?;
        similarity_json(smiles_a.trim(), smiles_b.trim(), algorithm)
    });
    let mut output = serde_json::json!({
        "algorithm": algorithm.to_ascii_lowercase(),
        "records": records,
        "valid_count": valid_count,
        "error_count": lines.len() - valid_count,
    });
    add_batch_manifest(&mut output, "similarity", limits);
    Ok(output.to_string())
}

pub(super) fn batch_substructure_json(
    text: &str,
    limits: &BatchLimits,
    use_chirality: bool,
    rdkit_parity: bool,
) -> Result<String, String> {
    let lines = batch_lines(text, limits)?;
    let (records, valid_count) = batch_records(&lines, "input", "substructure", |input| {
        let (smiles, smarts) = input
            .split_once('\t')
            .ok_or_else(|| "expected SMILES<TAB>SMARTS".to_string())?;
        substructure_json(smiles.trim(), smarts.trim(), use_chirality, rdkit_parity)
    });
    let mut output = serde_json::json!({
        "records": records,
        "valid_count": valid_count,
        "error_count": lines.len() - valid_count,
    });
    add_batch_manifest(&mut output, "substructure", limits);
    Ok(output.to_string())
}

pub(super) fn batch_reactions_json(text: &str, limits: &BatchLimits) -> Result<String, String> {
    let lines = batch_lines(text, limits)?;
    let (records, valid_count) = batch_records(&lines, "input", "reaction", reaction_json);
    let mut output = serde_json::json!({
        "records": records,
        "valid_count": valid_count,
        "error_count": lines.len() - valid_count,
    });
    add_batch_manifest(&mut output, "reactions", limits);
    Ok(output.to_string())
}
