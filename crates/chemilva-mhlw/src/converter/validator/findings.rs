//! Typed findings that the correction pass can act on.

use super::{validate_cas, CasValidation};
use crate::ghs_codes;
use crate::schema::{HazardIdentificationHazardLabellingPrecautionaryStatements, SdsRoot};

/// `(category, index, code, full text)` of every precautionary statement, in
/// the order Prevention, Response, Storage, Disposal.
pub(super) fn precautionary_codes(
    ps: &HazardIdentificationHazardLabellingPrecautionaryStatements,
) -> Vec<(PCodeCategory, usize, &String, &Option<String>)> {
    let mut out = Vec::new();
    // Each sub-list has its own element type.
    macro_rules! collect {
        ($category:expr, $list:expr) => {
            for (i, s) in $list.iter().flatten().enumerate() {
                if let Some(code) = &s.precautionary_statement_code {
                    out.push(($category, i, code, &s.full_text));
                }
            }
        };
    }
    collect!(PCodeCategory::Prevention, ps.prevention);
    collect!(PCodeCategory::Response, ps.response);
    collect!(PCodeCategory::Storage, ps.storage);
    collect!(PCodeCategory::Disposal, ps.disposal);
    out
}

/// `(composition index, CAS number)` for every CAS number in Section 3.
pub(super) fn cas_numbers(sds: &SdsRoot) -> impl Iterator<Item = (usize, &String)> {
    sds.composition
        .iter()
        .flat_map(|c| c.composition_and_concentration.iter().flatten())
        .enumerate()
        .flat_map(|(i, item)| {
            item.substance_identifiers
                .iter()
                .filter_map(|ids| ids.substance_identity.as_ref())
                .filter_map(|identity| identity.ca_sno.as_ref())
                .flat_map(|cas| cas.full_text.iter().flatten())
                .map(move |cas| (i, cas))
        })
}

/// Which sub-list a P-code belongs to within PrecautionaryStatements.
#[derive(Debug, Clone, PartialEq)]
pub enum PCodeCategory {
    Prevention,
    Response,
    Storage,
    Disposal,
}

impl std::fmt::Display for PCodeCategory {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Prevention => write!(f, "Prevention"),
            Self::Response => write!(f, "Response"),
            Self::Storage => write!(f, "Storage"),
            Self::Disposal => write!(f, "Disposal"),
        }
    }
}

/// An actionable validation finding with enough context to apply a correction.
///
/// Unlike the string-based [`validate()`] warnings, these carry the structured
/// field path and the pre-computed correct value so [`crate::converter::corrector`]
/// can apply fixes without re-parsing warning messages.
#[derive(Debug, Clone)]
pub enum ValidationFinding {
    /// An H-code in `HazardLabelling.HazardStatement` is not in the GHS H-code list.
    UnknownHCode {
        /// The invalid code as extracted (e.g. `"H999"`).
        code: String,
        /// Full text of the hazard statement (for LLM context).
        full_text: Option<String>,
        /// Zero-based index into `HazardStatement[]`.
        statement_index: usize,
    },
    /// A P-code in `PrecautionaryStatements` is not in the GHS P-code list.
    UnknownPCode {
        /// The invalid code as extracted (e.g. `"P286"`).
        code: String,
        /// Full text of the precautionary statement (for LLM context).
        full_text: Option<String>,
        /// Which sub-list the entry belongs to.
        category: PCodeCategory,
        /// Zero-based index within that sub-list.
        statement_index: usize,
    },
    /// A CAS number whose check digit does not match; `expected_digit` is already computed.
    CasCheckDigit {
        /// The CAS string with the wrong check digit (e.g. `"238016-30-4"`).
        cas: String,
        /// Zero-based index into `CompositionAndConcentration[]`.
        composition_index: usize,
        /// The digit the weighted-sum algorithm requires.
        expected_digit: u32,
    },
}

/// Collect actionable [`ValidationFinding`]s for Sections 2 (GHS codes) and 3 (CAS).
///
/// These are the findings that [`crate::converter::corrector::apply_correction_pass`]
/// can act on.  Structural presence-check warnings (missing sections, missing supplier
/// info, etc.) are **not** included here because they cannot be corrected without
/// regenerating the entire section.
///
/// This function is independent of [`validate()`] and can be called before or after
/// it without affecting the existing warning pipeline.
pub fn collect_findings(sds: &SdsRoot) -> Vec<ValidationFinding> {
    let mut findings: Vec<ValidationFinding> = Vec::new();

    let labelling = sds
        .hazard_identification
        .as_ref()
        .and_then(|hz| hz.hazard_labelling.as_ref());
    if let Some(hl) = labelling {
        for (i, s) in hl.hazard_statement.iter().flatten().enumerate() {
            if let Some(code) = &s.hazard_statement_code {
                if !ghs_codes::is_valid_h_code(&code.to_uppercase()) {
                    findings.push(ValidationFinding::UnknownHCode {
                        code: code.clone(),
                        full_text: s.full_text.clone(),
                        statement_index: i,
                    });
                }
            }
        }
        for (category, i, code, full_text) in hl
            .precautionary_statements
            .iter()
            .flat_map(precautionary_codes)
        {
            if !ghs_codes::is_valid_p_code(&code.to_uppercase()) {
                findings.push(ValidationFinding::UnknownPCode {
                    code: code.clone(),
                    full_text: full_text.clone(),
                    category,
                    statement_index: i,
                });
            }
        }
    }

    for (i, cas) in cas_numbers(sds) {
        if let CasValidation::InvalidCheckDigit { expected } = validate_cas(cas) {
            findings.push(ValidationFinding::CasCheckDigit {
                cas: cas.clone(),
                composition_index: i,
                expected_digit: expected,
            });
        }
    }

    findings
}
