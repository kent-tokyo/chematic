mod cas;
mod country;
mod findings;
mod source;

use findings::{cas_numbers, precautionary_codes};

pub(crate) use cas::{validate_cas, validate_cas_format, CasValidation};
pub use country::validate_country;
pub use findings::{collect_findings, PCodeCategory, ValidationFinding};
pub use source::verify_against_source;

use crate::ghs_codes;
use crate::schema::{HazardIdentificationClassification, SdsRoot};

// ---------------------------------------------------------------------------
// Typed finding
// ---------------------------------------------------------------------------

/// A structured validation finding.
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct Finding {
    pub level: String, // "CRIT" | "HIGH" | "MED" | "LOW" | "WARN"
    pub rule: String,  // e.g. "S2-GHS-INCOMPLETE", "STRUCTURAL", "SourceVerify"
    pub message: String,
}

impl std::fmt::Display for Finding {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self.rule.as_str() {
            "STRUCTURAL" => write!(f, "{}", self.message),
            rule if self.level == "WARN" && !rule.starts_with('S') => {
                write!(f, "[{}] {}", rule, self.message)
            }
            _ => write!(f, "[{}][{}] {}", self.level, self.rule, self.message),
        }
    }
}

/// Parse a single warning string into a typed [`Finding`].
fn parse_finding(w: &str) -> Finding {
    // [LEVEL][RULE] message
    if let Some(rest) = w.strip_prefix('[') {
        if let Some(level_end) = rest.find(']') {
            let level = &rest[..level_end];
            let after = &rest[level_end + 1..];
            if let Some(rule_part) = after.strip_prefix('[') {
                if let Some(rule_end) = rule_part.find(']') {
                    return Finding {
                        level: level.to_string(),
                        rule: rule_part[..rule_end].to_string(),
                        message: rule_part[rule_end + 2..].trim().to_string(),
                    };
                }
            }
            // [SourceVerify] / [China] / [Korea] / [Taiwan]
            return Finding {
                level: "WARN".to_string(),
                rule: level.to_string(),
                message: after.trim_start_matches(']').trim().to_string(),
            };
        }
    }
    // plain structural warning
    Finding {
        level: "WARN".to_string(),
        rule: "STRUCTURAL".to_string(),
        message: w.to_string(),
    }
}

/// Typed variant of [`validate`]. Returns structured [`Finding`]s instead of raw strings.
pub fn validate_typed(sds: &SdsRoot) -> Vec<Finding> {
    validate(sds).iter().map(|s| parse_finding(s)).collect()
}

// ── Phase 1 helpers ──────────────────────────────────────────────────────────

/// Returns true if `s` looks like a date (contains a 4-digit year or a Japanese era year).
fn looks_like_date(s: &str) -> bool {
    let s = s.trim();
    // Western year: 4-digit (YYYY) or 8-digit (YYYYMMDD) sequence starting with 1 or 2.
    if s.split(|c: char| !c.is_ascii_digit()).any(|tok| {
        (tok.len() == 4 || tok.len() == 8) && tok.starts_with(|c: char| c == '1' || c == '2')
    }) {
        return true;
    }
    // Japanese era date: contains "年" (year kanji) and at least one digit.
    if s.contains('年') && s.chars().any(|c| c.is_ascii_digit()) {
        return true;
    }
    false
}

/// Placeholder / generic values that should not appear as product names.
const PLACEHOLDER_NAMES: &[&str] = &[
    "n/a",
    "na",
    "unknown",
    "不明",
    "未定",
    "化学物質",
    "chemical substance",
    "substance",
    "物質名",
    "product",
    "製品名",
];

fn is_placeholder(s: &str) -> bool {
    let lower = s.trim().to_lowercase();
    PLACEHOLDER_NAMES.contains(&lower.as_str()) || lower.is_empty()
}

/// "非危険物" を意味する分類値。これらだけが存在する場合は実質的な危険分類なし。
const NOT_CLASSIFIED_PATTERNS: &[&str] = &[
    "not classified",
    "not applicable",
    "n/a",
    "na",
    "分類できない",
    "分類対象外",
    "区分外",
    "該当なし",
    "データなし",
    "不适用",
    "不分类",
    "无资料",
    // 「分類不明 / 分类不明」= data unavailable, treat same as not-classified
    "分類不明",
    "分类不明",
];

fn is_not_classified(s: &str) -> bool {
    let lower = s.trim().to_lowercase();
    NOT_CLASSIFIED_PATTERNS.iter().any(|&p| lower.contains(p)) || lower.is_empty()
}

/// Returns true if Classification contains at least one real hazard category
/// (i.e., at least one field that is not empty / "not classified" / "not applicable").
fn classification_has_real_hazard(c: &HazardIdentificationClassification) -> bool {
    let Ok(v) = serde_json::to_value(c) else {
        return false;
    };
    let mut strings: Vec<String> = Vec::new();
    collect_strings(&v, &mut strings);
    strings.iter().any(|s| !is_not_classified(s))
}

/// Collect every string leaf in a serde_json::Value tree into `out`.
fn collect_strings(v: &serde_json::Value, out: &mut Vec<String>) {
    match v {
        serde_json::Value::String(s) => out.push(s.clone()),
        serde_json::Value::Object(map) => map.values().for_each(|v| collect_strings(v, out)),
        serde_json::Value::Array(arr) => arr.iter().for_each(|v| collect_strings(v, out)),
        _ => {}
    }
}

/// Performs post-deserialization structural checks on all 16 SDS sections.
/// Does not hard-fail so partial results are still usable.
pub fn validate(sds: &SdsRoot) -> Vec<String> {
    let mut w: Vec<String> = Vec::new();
    check_product_and_hazards(sds, &mut w);
    check_composition(sds, &mut w);
    check_sections_present(sds, &mut w);
    check_dates_and_names(sds, &mut w);
    check_concentrations(sds, &mut w);
    check_statements_present(sds, &mut w);
    check_ghs_elements(sds, &mut w);
    check_cas_and_names(sds, &mut w);
    check_transport(sds, &mut w);
    check_duplicate_codes(sds, &mut w);
    check_units(sds, &mut w);
    w
}

macro_rules! missing {
    ($w:ident, $section:literal) => {
        $w.push(format!(
            "{}: section not extracted — check source document.",
            $section
        ))
    };
}

fn check_product_and_hazards(sds: &SdsRoot, w: &mut Vec<String>) {
    // ── Section 1: Identification ─────────────────────────────────────────────
    match &sds.identification {
        None => missing!(w, "Section 1 (Identification)"),
        Some(id) => {
            let has_name = id
                .trade_product_identity
                .as_ref()
                .map(|t| t.trade_name_jp.is_some() || t.trade_name_en.is_some())
                .unwrap_or(false);
            if !has_name {
                w.push(
                    "Section 1 (Identification): no product name (TradeNameJP/TradeNameEN).".into(),
                );
            }
            if id.supplier_information.is_none() {
                w.push("Section 1 (Identification): SupplierInformation is missing.".into());
            }
        }
    }

    // ── Section 2: HazardIdentification ──────────────────────────────────────
    match &sds.hazard_identification {
        None => missing!(w, "Section 2 (HazardIdentification)"),
        Some(hz) => {
            if hz.classification.is_none() && hz.hazard_labelling.is_none() {
                w.push("Section 2 (HazardIdentification): neither Classification nor HazardLabelling extracted.".into());
            }
            if let Some(hl) = &hz.hazard_labelling {
                // GHS H-code validation
                if let Some(stmts) = &hl.hazard_statement {
                    for s in stmts {
                        if let Some(code) = &s.hazard_statement_code {
                            let upper = code.to_uppercase();
                            if !ghs_codes::is_valid_h_code(&upper) {
                                w.push(format!(
                                    "Section 2 (HazardStatement): unknown H-code '{code}'"
                                ));
                            }
                        }
                    }
                }
                // GHS P-code validation
                for (_, _, code, _) in hl
                    .precautionary_statements
                    .iter()
                    .flat_map(precautionary_codes)
                {
                    if !ghs_codes::is_valid_p_code(&code.to_uppercase()) {
                        w.push(format!(
                            "Section 2 (PrecautionaryStatement): unknown P-code '{code}'"
                        ));
                    }
                }
            }
        }
    }
}

fn check_composition(sds: &SdsRoot, w: &mut Vec<String>) {
    // ── Section 3: Composition ────────────────────────────────────────────────
    match &sds.composition {
        None => missing!(w, "Section 3 (Composition)"),
        Some(comp) => {
            let items = comp.composition_and_concentration.as_deref().unwrap_or(&[]);
            if items.is_empty() {
                w.push("Section 3 (Composition): CompositionAndConcentration is empty.".into());
            }
            // CAS number format and check-digit validation
            for (i, cas) in cas_numbers(sds) {
                match validate_cas(cas) {
                    CasValidation::Ok => {}
                    CasValidation::InvalidFormat => {
                        w.push(format!(
                            "Section 3 (Composition[{i}]): invalid CAS format '{cas}' \
                             (expected \\d{{2,7}}-\\d{{2}}-\\d)"
                        ));
                    }
                    CasValidation::InvalidCheckDigit { expected } => {
                        w.push(format!(
                            "Section 3 (Composition[{i}]): CAS check digit mismatch \
                             '{cas}' (expected check digit {expected}, source has {})",
                            cas.chars().last().unwrap_or('?')
                        ));
                    }
                }
            }
        }
    }
}

fn check_sections_present(sds: &SdsRoot, w: &mut Vec<String>) {
    // ── Section 4: FirstAidMeasures ───────────────────────────────────────────
    if sds.first_aid_measures.is_none() {
        missing!(w, "Section 4 (FirstAidMeasures)");
    }

    // ── Section 5: FireFightingMeasures ───────────────────────────────────────
    if sds.fire_fighting_measures.is_none() {
        missing!(w, "Section 5 (FireFightingMeasures)");
    }

    // ── Section 6: AccidentalReleaseMeasures ─────────────────────────────────
    if sds.accidental_release_measures.is_none() {
        missing!(w, "Section 6 (AccidentalReleaseMeasures)");
    }

    // ── Section 7: HandlingAndStorage ────────────────────────────────────────
    if sds.handling_and_storage.is_none() {
        missing!(w, "Section 7 (HandlingAndStorage)");
    }

    // ── Section 8: ExposureControlPersonalProtection ─────────────────────────
    if sds.exposure_control_personal_protection.is_none() {
        missing!(w, "Section 8 (ExposureControlPersonalProtection)");
    }

    // ── Section 9: PhysicalChemicalProperties ────────────────────────────────
    if sds.physical_chemical_properties.is_none() {
        missing!(w, "Section 9 (PhysicalChemicalProperties)");
    }

    // ── Section 10: StabilityReactivity ──────────────────────────────────────
    match &sds.stability_reactivity {
        None => missing!(w, "Section 10 (StabilityReactivity)"),
        Some(sr) => {
            if sr.stability_description.is_none() && sr.reactivity_description.is_none() {
                w.push("Section 10 (StabilityReactivity): neither StabilityDescription nor ReactivityDescription extracted.".into());
            }
        }
    }

    // ── Section 11: ToxicologicalInformation ─────────────────────────────────
    match &sds.toxicological_information {
        None => missing!(w, "Section 11 (ToxicologicalInformation)"),
        Some(list) if list.is_empty() => {
            w.push("Section 11 (ToxicologicalInformation): array is present but empty.".into());
        }
        _ => {}
    }

    // ── Section 12: EcologicalInformation ────────────────────────────────────
    match &sds.ecological_information {
        None => missing!(w, "Section 12 (EcologicalInformation)"),
        Some(list) if list.is_empty() => {
            w.push("Section 12 (EcologicalInformation): array is present but empty.".into());
        }
        _ => {}
    }

    // ── Section 13: DisposalConsiderations ───────────────────────────────────
    if sds.disposal_considerations.is_none() {
        missing!(w, "Section 13 (DisposalConsiderations)");
    }

    // ── Section 14: TransportInformation ─────────────────────────────────────
    if sds.transport_information.is_none() {
        missing!(w, "Section 14 (TransportInformation)");
    }

    // ── Section 15: RegulatoryInformation ────────────────────────────────────
    if sds.regulatory_information.is_none() {
        missing!(w, "Section 15 (RegulatoryInformation)");
    }

    // ── Section 16: OtherInformation ─────────────────────────────────────────
    if sds.other_information.is_none() {
        missing!(w, "Section 16 (OtherInformation)");
    }
}

fn check_dates_and_names(sds: &SdsRoot, w: &mut Vec<String>) {
    // ── Phase 1: cross-section consistency & value sanity ────────────────────

    // Date format: IssueDate / RevisionDate
    if let Some(ds) = &sds.datasheet {
        if let Some(d) = &ds.issue_date {
            if !looks_like_date(d) {
                w.push(format!(
                    "Datasheet.IssueDate '{d}' does not look like a valid date."
                ));
            }
        }
        for d in ds.revision_date.iter().flatten() {
            if !looks_like_date(d) {
                w.push(format!(
                    "Datasheet.RevisionDate '{d}' does not look like a valid date."
                ));
            }
        }
    }

    // ProductName quality
    if let Some(id) = &sds.identification {
        if let Some(tpi) = &id.trade_product_identity {
            for (field, val) in [
                ("TradeNameJP", tpi.trade_name_jp.as_deref()),
                ("TradeNameEN", tpi.trade_name_en.as_deref()),
            ] {
                if let Some(name) = val {
                    if is_placeholder(name) {
                        w.push(format!(
                            "Section 1 (Identification.{field}): value '{name}' looks like a placeholder."
                        ));
                    }
                }
            }
        }
    }
}

fn check_concentrations(sds: &SdsRoot, w: &mut Vec<String>) {
    // Concentration range: numeric % values should be 0-100
    if let Some(comp) = &sds.composition {
        for (i, item) in comp
            .composition_and_concentration
            .iter()
            .flatten()
            .enumerate()
        {
            if let Some(conc) = &item.concentration {
                if let Some(nr) = &conc.numeric_range_with_unit_and_qualifier {
                    let is_percent = nr.unit.as_deref().map(|u| u.contains('%')).unwrap_or(false);
                    if is_percent {
                        let values: Vec<f64> = [
                            nr.exact_value.as_ref().and_then(|v| v.value),
                            nr.lower_value.as_ref().and_then(|v| v.value),
                            nr.upper_value.as_ref().and_then(|v| v.value),
                        ]
                        .into_iter()
                        .flatten()
                        .collect();
                        for v in values {
                            if !(0.0..=100.0).contains(&v) {
                                w.push(format!(
                                    "Section 3 (Composition[{i}]): concentration {v}% is outside the \
                                     valid range 0-100."
                                ));
                            }
                        }
                    }
                }
            }
        }
    }
}

fn check_statements_present(sds: &SdsRoot, w: &mut Vec<String>) {
    // Cross-consistency: real hazard Classification present but HazardStatement absent.
    // Skip non-hazardous substances (all categories "not classified" / "not applicable").
    if let Some(hz) = &sds.hazard_identification {
        let has_real_classification = hz
            .classification
            .as_ref()
            .map(classification_has_real_hazard)
            .unwrap_or(false);
        let has_hazard_statement = hz
            .hazard_labelling
            .as_ref()
            .and_then(|hl| hl.hazard_statement.as_ref())
            .map(|s| !s.is_empty())
            .unwrap_or(false);
        if has_real_classification && !has_hazard_statement {
            w.push(
                "Section 2 (HazardIdentification): Classification is present but \
                 HazardStatement is absent — verify labelling completeness."
                    .into(),
            );
        }
    }
}

fn check_ghs_elements(sds: &SdsRoot, w: &mut Vec<String>) {
    // ── MHLW §3 compliance rules ─────────────────────────────────────────────

    // [HIGH] S2-GHS-INCOMPLETE: H-codes present but GHS labelling elements missing.
    if let Some(hz) = &sds.hazard_identification {
        if let Some(hl) = &hz.hazard_labelling {
            let has_h_codes = hl
                .hazard_statement
                .as_deref()
                .map(|s| !s.is_empty())
                .unwrap_or(false);
            if has_h_codes {
                if hl
                    .hazard_pictogram
                    .as_deref()
                    .map(|p| p.is_empty())
                    .unwrap_or(true)
                {
                    w.push(
                        "[HIGH][S2-GHS-INCOMPLETE] Section 2: HazardStatement present but \
                         HazardPictogram is empty — GHS labelling incomplete."
                            .into(),
                    );
                }
                if hl
                    .signal_word
                    .as_deref()
                    .map(|s| s.trim().is_empty())
                    .unwrap_or(true)
                {
                    w.push(
                        "[HIGH][S2-GHS-INCOMPLETE] Section 2: HazardStatement present but \
                         SignalWord is missing — GHS labelling incomplete."
                            .into(),
                    );
                }
                if hz.classification.is_none() {
                    w.push(
                        "[HIGH][S2-GHS-INCOMPLETE] Section 2: HazardStatement present but \
                         Classification is missing — MHLW format requires both."
                            .into(),
                    );
                }
            }
        }
    }
}

fn check_cas_and_names(sds: &SdsRoot, w: &mut Vec<String>) {
    // [HIGH] S3-CAS-WITHOUT-NAME / S3-NAME-WITHOUT-CAS.
    if let Some(comp) = &sds.composition {
        for (i, item) in comp
            .composition_and_concentration
            .iter()
            .flatten()
            .enumerate()
        {
            if let Some(ids) = &item.substance_identifiers {
                let has_cas = ids
                    .substance_identity
                    .as_ref()
                    .and_then(|si| si.ca_sno.as_ref())
                    .and_then(|c| c.full_text.as_ref())
                    .map(|ft| ft.iter().any(|s| !s.trim().is_empty()))
                    .unwrap_or(false);
                let has_name = ids
                    .substance_names
                    .as_ref()
                    .map(|n| {
                        n.iupac_name
                            .as_deref()
                            .is_some_and(|s| !s.trim().is_empty())
                            || n.generic_name
                                .as_deref()
                                .is_some_and(|s| !s.trim().is_empty())
                    })
                    .unwrap_or(false)
                    || ids
                        .common_name
                        .as_ref()
                        .and_then(|cn| cn.other_name.as_ref())
                        .map(|names| names.iter().any(|s| !s.trim().is_empty()))
                        .unwrap_or(false);
                if has_cas && !has_name {
                    w.push(format!(
                        "[HIGH][S3-CAS-WITHOUT-NAME] Section 3 (Composition[{i}]): \
                         CAS number present but substance name is missing."
                    ));
                } else if has_name && !has_cas {
                    w.push(format!(
                        "[HIGH][S3-NAME-WITHOUT-CAS] Section 3 (Composition[{i}]): \
                         substance name present but CAS number is missing."
                    ));
                }
            }
        }
    }
}

fn check_transport(sds: &SdsRoot, w: &mut Vec<String>) {
    // [HIGH] S14-UN-INCOMPLETE: UN number present but required transport fields missing.
    if let Some(ti) = &sds.transport_information {
        for regs in ti.international_regulations.iter().flatten() {
            for reg_name in regs.regulation_name.iter().flatten() {
                if let Some(un) = &reg_name.un_no {
                    if !un.trim().is_empty() {
                        if reg_name
                            .proper_shipping_name
                            .as_deref()
                            .map(|s| s.trim().is_empty())
                            .unwrap_or(true)
                        {
                            w.push(format!(
                                "[HIGH][S14-UN-INCOMPLETE] Section 14: UN No. '{un}' present but \
                                 ProperShippingName is missing."
                            ));
                        }
                        if reg_name
                            .packing_group
                            .as_deref()
                            .map(|s| s.trim().is_empty())
                            .unwrap_or(true)
                        {
                            w.push(format!(
                                "[HIGH][S14-UN-INCOMPLETE] Section 14: UN No. '{un}' present but \
                                 PackingGroup is missing."
                            ));
                        }
                    }
                }
            }
        }
    }
}

fn check_duplicate_codes(sds: &SdsRoot, w: &mut Vec<String>) {
    // [MED] S2-DUPLICATE-HCODE / S2-DUPLICATE-PCODE.
    if let Some(hz) = &sds.hazard_identification {
        if let Some(hl) = &hz.hazard_labelling {
            // H-codes
            let h_codes: Vec<String> = hl
                .hazard_statement
                .iter()
                .flatten()
                .filter_map(|s| s.hazard_statement_code.clone())
                .map(|c| c.to_uppercase())
                .collect();
            let mut seen_h = std::collections::HashSet::new();
            for code in &h_codes {
                if !seen_h.insert(code.as_str()) {
                    w.push(format!(
                        "[MED][S2-DUPLICATE-HCODE] Section 2: H-code '{code}' appears more than once."
                    ));
                }
            }
            let mut seen_p = std::collections::HashSet::new();
            for (_, _, code, _) in hl
                .precautionary_statements
                .iter()
                .flat_map(precautionary_codes)
            {
                let code = code.to_uppercase();
                if !seen_p.insert(code.clone()) {
                    w.push(format!(
                        "[MED][S2-DUPLICATE-PCODE] Section 2: P-code '{code}' appears more than once."
                    ));
                }
            }
        }
    }
}

fn check_units(sds: &SdsRoot, w: &mut Vec<String>) {
    // [MED] S9-VALUE-WITHOUT-UNIT: numeric physical property value without a unit.
    if let Some(pcp) = &sds.physical_chemical_properties {
        let Ok(v) = serde_json::to_value(pcp) else {
            return;
        };
        check_numeric_without_unit(&v, w);
    }
}

/// Walk a JSON value tree and warn for every `NumericRangeWithUnitAndQualifier`-shaped
/// object that has a numeric value but no `Unit` field.
fn check_numeric_without_unit(v: &serde_json::Value, w: &mut Vec<String>) {
    match v {
        serde_json::Value::Object(map) => {
            let has_value = map.contains_key("ExactValue")
                || map.contains_key("UpperValue")
                || map.contains_key("LowerValue");
            let has_unit = map
                .get("Unit")
                .and_then(|u| u.as_str())
                .map(|s| !s.trim().is_empty())
                .unwrap_or(false);
            let has_additional_info = map.contains_key("AdditionalInfo");
            if has_value && !has_unit && !has_additional_info {
                w.push(
                    "[MED][S9-VALUE-WITHOUT-UNIT] Section 9: numeric physical property \
                     value present without a Unit — add unit (e.g. \"°C\", \"kPa\", \"g/cm³\")."
                        .into(),
                );
            }
            for child in map.values() {
                check_numeric_without_unit(child, w);
            }
        }
        serde_json::Value::Array(arr) => {
            for child in arr {
                check_numeric_without_unit(child, w);
            }
        }
        _ => {}
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_looks_like_date_valid() {
        assert!(looks_like_date("2024-03-15"));
        assert!(looks_like_date("2024/03/15"));
        assert!(looks_like_date("令和6年3月15日"));
        assert!(looks_like_date("20240315"));
    }

    #[test]
    fn test_looks_like_date_invalid() {
        assert!(!looks_like_date("不明"));
        assert!(!looks_like_date("N/A"));
        assert!(!looks_like_date("改訂"));
    }
}
