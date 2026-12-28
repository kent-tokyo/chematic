//! Validation-driven correction pass.
//!
//! After the primary LLM extraction, [`apply_correction_pass`] looks at the
//! typed [`ValidationFinding`]s returned by [`super::validator::collect_findings`]
//! and applies targeted fixes:
//!
//! * **CAS check-digit mismatches** — fixed deterministically by recomputing the
//!   last digit.  No second LLM call is needed.
//! * **Unknown GHS H-codes / P-codes** — a single batched LLM call supplies
//!   the source text excerpt so the model can propose corrections based on
//!   what the original document actually says.
//!
//! The pass is **opt-in** (controlled by `ConvertConfig::correction`) and is
//! **fail-safe**: any error (LLM failure, JSON parse failure, response
//! validation failure) leaves the `SdsRoot` unchanged and appends a warning to
//! the notes vector — the overall conversion never fails because of the
//! correction pass.

use serde::Deserialize;
use tracing::warn;

use crate::ghs_codes;
use crate::schema::SdsRoot;

use super::llm::LlmBackend;
use super::validator::{PCodeCategory, ValidationFinding};

// ---------------------------------------------------------------------------
// Public configuration
// ---------------------------------------------------------------------------

/// Configuration for the optional validation-driven correction pass.
///
/// Currently no knobs are exposed; the struct exists so callers can opt in
/// via `ConvertConfig::correction = Some(CorrectionConfig::default())` and
/// future per-call overrides (e.g. model selection) can be added without a
/// breaking change.
#[derive(Debug, Clone, Default)]
pub struct CorrectionConfig {
    // Reserved for future extension (e.g. custom model override).
}

// ---------------------------------------------------------------------------
// Public entry point
// ---------------------------------------------------------------------------

/// Return value of [`apply_correction_pass`].
pub struct CorrectionResult {
    pub sds: SdsRoot,
    pub notes: Vec<String>,
    /// CAS numbers that were deterministically corrected (new value after fix).
    /// `verify_against_source` skips these to avoid false-positive SourceVerify warnings.
    pub corrected_cas_values: Vec<String>,
}

/// Apply a validation-driven correction pass to `sds`.
///
/// Returns `(corrected_sds, notes)` where `notes` is a list of human-readable
/// messages describing each change made (or each error that prevented a
/// correction).  On total LLM failure the original `sds` is returned unchanged.
///
/// # Arguments
///
/// * `sds` — the SdsRoot produced by the primary LLM extraction.
/// * `source_text` — the raw text extracted from the source document, used
///   to supply a Section 2 excerpt to the LLM so it can ground its corrections.
/// * `findings` — output of [`super::validator::collect_findings`]; only
///   `UnknownHCode`, `UnknownPCode`, and `CasCheckDigit` variants are acted on.
/// * `backend` — any [`LlmBackend`] implementation.
/// * `_config` — reserved for future per-call options.
pub async fn apply_correction_pass<B: LlmBackend + Sync>(
    mut sds: SdsRoot,
    source_text: &str,
    findings: &[ValidationFinding],
    backend: &B,
    _config: &CorrectionConfig,
) -> CorrectionResult {
    let mut notes: Vec<String> = Vec::new();
    let mut corrected_cas_values: Vec<String> = Vec::new();

    // ── Partition findings ────────────────────────────────────────────────────
    let cas_findings: Vec<&ValidationFinding> = findings
        .iter()
        .filter(|f| matches!(f, ValidationFinding::CasCheckDigit { .. }))
        .collect();
    let code_findings: Vec<&ValidationFinding> = findings
        .iter()
        .filter(|f| {
            matches!(
                f,
                ValidationFinding::UnknownHCode { .. } | ValidationFinding::UnknownPCode { .. }
            )
        })
        .collect();

    // ── CAS: deterministic fix ────────────────────────────────────────────────
    for finding in &cas_findings {
        if let ValidationFinding::CasCheckDigit {
            cas,
            composition_index,
            expected_digit,
        } = finding
        {
            let fixed = fix_cas_check_digit(cas, *expected_digit);
            for text in cas_texts(&mut sds, *composition_index) {
                if text == cas {
                    notes.push(format!(
                        "CAS corrected: '{cas}' → '{fixed}' \
                         (composition[{composition_index}])"
                    ));
                    corrected_cas_values.push(fixed.clone());
                    *text = fixed.clone();
                }
            }
        }
    }

    // ── H/P-codes: LLM batch correction ──────────────────────────────────────
    if !code_findings.is_empty() {
        match query_code_corrections(source_text, &code_findings, backend).await {
            Ok(corrections) => {
                apply_code_corrections(&mut sds, &code_findings, &corrections, &mut notes);
            }
            Err(e) => {
                warn!("correction pass: LLM call failed — {e}");
                notes.push(format!(
                    "Correction pass: LLM call failed ({e}); H/P-code corrections skipped."
                ));
            }
        }
    }

    CorrectionResult {
        sds,
        notes,
        corrected_cas_values,
    }
}

// ---------------------------------------------------------------------------
// CAS deterministic fix
// ---------------------------------------------------------------------------

/// The CAS strings of one composition row.
fn cas_texts(sds: &mut SdsRoot, row: usize) -> &mut [String] {
    sds.composition
        .as_mut()
        .and_then(|c| c.composition_and_concentration.as_mut())
        .and_then(|items| items.get_mut(row))
        .and_then(|item| item.substance_identifiers.as_mut())
        .and_then(|ids| ids.substance_identity.as_mut())
        .and_then(|identity| identity.ca_sno.as_mut())
        .and_then(|cas| cas.full_text.as_deref_mut())
        .unwrap_or_default()
}

/// Replace the check digit of a CAS number with `expected_digit`.
///
/// Assumes `cas` has already been validated as format-correct (i.e. it ends
/// with exactly one digit character).
fn fix_cas_check_digit(cas: &str, expected_digit: u32) -> String {
    debug_assert!(cas.ends_with(|c: char| c.is_ascii_digit()));
    let base = &cas[..cas.len().saturating_sub(1)];
    format!("{base}{expected_digit}")
}

// ---------------------------------------------------------------------------
// H/P-code LLM batch correction
// ---------------------------------------------------------------------------

/// One entry in the correction response array returned by the LLM.
#[derive(Debug, Deserialize)]
struct CorrectionEntry {
    original: String,
    /// `null` means the LLM could not find a valid replacement — delete entry.
    corrected: Option<String>,
    #[allow(dead_code)]
    reason: Option<String>,
}

/// Call the LLM once with all invalid H/P codes and parse a JSON array of
/// [`CorrectionEntry`] values.
async fn query_code_corrections<B: LlmBackend + Sync>(
    source_text: &str,
    findings: &[&ValidationFinding],
    backend: &B,
) -> Result<Vec<CorrectionEntry>, String> {
    let excerpt = extract_section2_excerpt(source_text);

    // Build a compact JSON array of the invalid codes with context.
    let mut invalid_items = Vec::new();
    for f in findings {
        match f {
            ValidationFinding::UnknownHCode {
                code, full_text, ..
            } => {
                let item = serde_json::json!({
                    "type": "H-code",
                    "invalid": code,
                    "full_text": full_text.as_deref().unwrap_or("")
                });
                invalid_items.push(item);
            }
            ValidationFinding::UnknownPCode {
                code,
                full_text,
                category,
                ..
            } => {
                let item = serde_json::json!({
                    "type": format!("P-code ({})", category),
                    "invalid": code,
                    "full_text": full_text.as_deref().unwrap_or("")
                });
                invalid_items.push(item);
            }
            _ => {}
        }
    }

    let invalid_json = serde_json::to_string(&invalid_items)
        .map_err(|e| format!("serialize invalid codes: {e}"))?;

    let system = "You are a GHS hazard/precautionary code validator. \
Respond ONLY with a valid JSON array — no markdown, no prose, no code fences.";

    let user = format!(
        "Source document excerpt (Section 2, ≤500 chars):\n\
<excerpt>\n{excerpt}\n</excerpt>\n\n\
The following GHS codes were extracted but are not in the official GHS code list:\n\
{invalid_json}\n\n\
For each invalid code, reply with exactly one JSON object:\n\
  {{\"original\": \"<invalid>\", \"corrected\": \"<valid GHS code>\", \"reason\": \"<brief>\"}}\n\
If no valid GHS code can be determined from the document, use null for \"corrected\".\n\
Reply ONLY with the JSON array."
    );

    let raw = backend
        .complete(system, &user)
        .await
        .map_err(|e| e.to_string())?;
    parse_correction_response(&raw)
}

/// Parse the LLM correction response into a `Vec<CorrectionEntry>`.
fn parse_correction_response(raw: &str) -> Result<Vec<CorrectionEntry>, String> {
    // Strip optional markdown code fences.
    let trimmed = raw.trim();
    let json_str = if trimmed.starts_with("```") {
        trimmed
            .lines()
            .skip(1) // skip opening ```
            .take_while(|l| !l.starts_with("```")) // up to closing ```
            .collect::<Vec<_>>()
            .join("\n")
    } else {
        trimmed.to_string()
    };

    // Find the JSON array.
    let start = json_str
        .find('[')
        .ok_or_else(|| "no '[' in LLM response".to_string())?;
    let end = json_str
        .rfind(']')
        .ok_or_else(|| "no ']' in LLM response".to_string())?;
    if end < start {
        return Err("malformed JSON array in LLM response".to_string());
    }

    let slice = &json_str[start..=end];
    serde_json::from_str::<Vec<CorrectionEntry>>(slice)
        .map_err(|e| format!("parse correction JSON: {e} — raw: {slice}"))
}

/// Extract up to 500 characters from the Section 2 area of the source text.
fn extract_section2_excerpt(source_text: &str) -> String {
    // Try to find a Section 2 heading (Japanese, English, or Chinese).
    let section2_markers = [
        "第2",
        "Section 2",
        "2.",
        "危険有害性の要約",
        "Hazard Identification",
        "危险性概述",
        "危害辨識",
    ];
    let section3_markers = ["第3", "Section 3", "3.", "組成", "Composition", "成分"];

    let lower = source_text;
    let start_pos = section2_markers
        .iter()
        .filter_map(|marker| lower.find(marker))
        .min()
        .unwrap_or(0);

    // Find where Section 3 starts (to limit the excerpt).
    let end_pos = section3_markers
        .iter()
        .filter_map(|marker| lower[start_pos..].find(marker).map(|p| p + start_pos))
        .filter(|&p| p > start_pos + 10) // avoid matching the same heading
        .min()
        .unwrap_or_else(|| {
            let mut end = (start_pos + 1000).min(source_text.len());
            while !source_text.is_char_boundary(end) {
                end -= 1;
            }
            end
        });

    let raw_excerpt = &source_text[start_pos..end_pos];
    // Limit to 500 bytes, but never split a multi-byte character.
    if raw_excerpt.len() <= 500 {
        raw_excerpt.to_string()
    } else {
        let mut cut = 500;
        while !raw_excerpt.is_char_boundary(cut) {
            cut -= 1;
        }
        raw_excerpt[..cut].to_string()
    }
}

// ---------------------------------------------------------------------------
// Apply LLM corrections to the SdsRoot
// ---------------------------------------------------------------------------

/// Apply the parsed [`CorrectionEntry`] list to the `sds`, guided by the
/// original `findings` to navigate to the right field paths.
fn apply_code_corrections(
    sds: &mut SdsRoot,
    findings: &[&ValidationFinding],
    corrections: &[CorrectionEntry],
    notes: &mut Vec<String>,
) {
    // Build a lookup: original_code → Option<corrected_code>
    // (last entry wins if duplicates).
    use std::collections::HashMap;
    let mut lookup: HashMap<&str, Option<&str>> = HashMap::new();
    for entry in corrections {
        lookup.insert(entry.original.as_str(), entry.corrected.as_deref());
    }

    // Deleting shifts later entries, so apply from the highest index down.
    let mut findings = findings.to_vec();
    findings.sort_by_key(|finding| {
        std::cmp::Reverse(match finding {
            ValidationFinding::UnknownHCode {
                statement_index, ..
            }
            | ValidationFinding::UnknownPCode {
                statement_index, ..
            } => *statement_index,
            _ => 0,
        })
    });

    for finding in findings {
        let (target, code, index) = match finding {
            ValidationFinding::UnknownHCode {
                code,
                statement_index,
                ..
            } => (CodeTarget::Hazard, code, *statement_index),
            ValidationFinding::UnknownPCode {
                code,
                category,
                statement_index,
                ..
            } => (CodeTarget::Precaution(category), code, *statement_index),
            // Already handled deterministically above.
            ValidationFinding::CasCheckDigit { .. } => continue,
        };
        let kind = target.kind();
        let Some(corrected) = lookup.get(code.as_str()) else {
            notes.push(format!(
                "{kind} '{code}': not in LLM correction response; kept as-is."
            ));
            continue;
        };
        let replacement = corrected.map(str::to_uppercase);
        if let (Some(upper), Some(suggested)) = (&replacement, corrected) {
            if !target.accepts(upper) {
                notes.push(format!(
                    "{kind} '{code}': LLM suggested '{suggested}' which is also invalid; kept original."
                ));
                continue;
            }
        }
        if !edit_statement(sds, &target, index, replacement.clone()) {
            continue;
        }
        let place = target.place(index);
        notes.push(match replacement {
            None => {
                format!("{kind} '{code}' deleted from {place} (LLM: no valid replacement found)")
            }
            Some(upper) => format!("{kind} corrected: '{code}' → '{upper}' at {place}"),
        });
    }
}

/// Which list an H- or P-code entry is in.
enum CodeTarget<'a> {
    Hazard,
    Precaution(&'a PCodeCategory),
}

impl CodeTarget<'_> {
    fn kind(&self) -> &'static str {
        match self {
            Self::Hazard => "H-code",
            Self::Precaution(_) => "P-code",
        }
    }

    fn accepts(&self, code: &str) -> bool {
        match self {
            Self::Hazard => ghs_codes::is_valid_h_code(code),
            Self::Precaution(_) => ghs_codes::is_valid_p_code(code),
        }
    }

    fn place(&self, index: usize) -> String {
        match self {
            Self::Hazard => format!("HazardStatement[{index}]"),
            Self::Precaution(category) => {
                format!("PrecautionaryStatements.{category}[{index}]")
            }
        }
    }
}

/// Sets the code of one entry, or removes the entry when `code` is `None`.
/// Returns `false` when there is no such entry.
fn edit_statement(
    sds: &mut SdsRoot,
    target: &CodeTarget<'_>,
    index: usize,
    code: Option<String>,
) -> bool {
    let Some(labelling) = sds
        .hazard_identification
        .as_mut()
        .and_then(|hz| hz.hazard_labelling.as_mut())
    else {
        return false;
    };
    // Each list has its own element type.
    macro_rules! edit {
        ($list:expr, $field:ident) => {{
            let Some(list) = $list.as_mut().filter(|list| index < list.len()) else {
                return false;
            };
            match code {
                Some(code) => list[index].$field = Some(code),
                None => {
                    list.remove(index);
                }
            }
        }};
    }
    match target {
        CodeTarget::Hazard => edit!(labelling.hazard_statement, hazard_statement_code),
        CodeTarget::Precaution(category) => {
            let Some(ps) = labelling.precautionary_statements.as_mut() else {
                return false;
            };
            match category {
                PCodeCategory::Prevention => edit!(ps.prevention, precautionary_statement_code),
                PCodeCategory::Response => edit!(ps.response, precautionary_statement_code),
                PCodeCategory::Storage => edit!(ps.storage, precautionary_statement_code),
                PCodeCategory::Disposal => edit!(ps.disposal, precautionary_statement_code),
            }
        }
    }
    true
}

// ---------------------------------------------------------------------------
// Unit tests
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn deleting_two_h_codes_keeps_the_valid_one() {
        let mut sds: SdsRoot = serde_json::from_value(serde_json::json!({
            "HazardIdentification": {"HazardLabelling": {"HazardStatement": [
                {"HazardStatementCode": "H998"},
                {"HazardStatementCode": "H999"},
                {"HazardStatementCode": "H225"}
            ]}}
        }))
        .unwrap();
        let findings: Vec<_> = ["H998", "H999"]
            .iter()
            .enumerate()
            .map(|(statement_index, code)| ValidationFinding::UnknownHCode {
                code: code.to_string(),
                statement_index,
                full_text: None,
            })
            .collect();
        let corrections = parse_correction_response(
            r#"[{"original":"H998","corrected":null},{"original":"H999","corrected":null}]"#,
        )
        .unwrap();
        apply_code_corrections(
            &mut sds,
            &findings.iter().collect::<Vec<_>>(),
            &corrections,
            &mut Vec::new(),
        );
        let left = sds.hazard_identification.unwrap().hazard_labelling.unwrap();
        let left: Vec<_> = left
            .hazard_statement
            .unwrap()
            .into_iter()
            .filter_map(|s| s.hazard_statement_code)
            .collect();
        assert_eq!(left, ["H225"]);
    }

    #[test]
    fn test_fix_cas_check_digit_replaces_last_digit() {
        assert_eq!(fix_cas_check_digit("238016-30-4", 3), "238016-30-3");
        assert_eq!(fix_cas_check_digit("64-17-5", 5), "64-17-5");
        assert_eq!(fix_cas_check_digit("7732-18-5", 5), "7732-18-5");
        assert_eq!(fix_cas_check_digit("7732-18-9", 5), "7732-18-5");
    }

    #[test]
    fn test_parse_correction_response_valid() {
        let raw = r#"[{"original":"P286","corrected":"P285","reason":"typo"},{"original":"H999","corrected":null,"reason":"not found"}]"#;
        let entries = parse_correction_response(raw).unwrap();
        assert_eq!(entries.len(), 2);
        assert_eq!(entries[0].original, "P286");
        assert_eq!(entries[0].corrected.as_deref(), Some("P285"));
        assert_eq!(entries[1].original, "H999");
        assert!(entries[1].corrected.is_none());
    }

    #[test]
    fn test_parse_correction_response_with_fences() {
        let raw = "```json\n[{\"original\":\"P289\",\"corrected\":\"P280\",\"reason\":\"closest match\"}]\n```";
        let entries = parse_correction_response(raw).unwrap();
        assert_eq!(entries.len(), 1);
        assert_eq!(entries[0].corrected.as_deref(), Some("P280"));
    }

    #[test]
    fn test_extract_section2_excerpt_english() {
        let text = "Product Name: Ethanol\n\
Section 1. Identification\n...\n\
Section 2. Hazard Identification\nFlammable liquid\nH225, H302\n\
Section 3. Composition\n...";
        let excerpt = extract_section2_excerpt(text);
        assert!(excerpt.contains("Hazard Identification") || excerpt.contains("H225"));
        assert!(excerpt.len() <= 500);
    }

    #[test]
    fn a_long_excerpt_is_cut_between_characters() {
        // No Section 3 heading, and byte 1000 falls inside a character.
        let text = format!("危険有害性の要約ab{}", "引".repeat(400));
        let excerpt = extract_section2_excerpt(&text);
        assert!(excerpt.len() <= 500 && text.starts_with(&excerpt));
    }
}
