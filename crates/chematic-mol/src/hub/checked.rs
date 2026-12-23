//! Checked conversion for any hub route: every record is written on its
//! own, read back with chematic's reader for the output format, and
//! compared with the source by [`crate::chem_diff::diff_molecules`].
//!
//! A record is accepted or rejected by [`HubCheckPolicy`]; the record keeps
//! the per-aspect comparison so the caller can report why. Title, data
//! fields and coordinates are reported separately. Callers can explicitly
//! require their preservation without changing the legacy graph-only policies.

use super::{
    HubError, HubOptions, HubStructure, graph, hub_format, hub_read_bytes, hub_write_bytes,
};
use crate::chem_diff::{DiffAspect, DiffStatus, MolDiff, diff_molecules};
use chematic_core::Molecule;

/// Which comparison outcomes reject a record.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, serde::Serialize)]
#[serde(rename_all = "snake_case")]
pub enum HubCheckPolicy {
    /// Reject `changed`, `lost` and `unverified` aspects.
    #[default]
    Strict,
    /// Reject `changed` and `unverified`; accept (and report) `lost`.
    AllowLoss,
    /// Accept every record that converts; only report.
    ReportOnly,
}

impl HubCheckPolicy {
    /// Parse `strict`, `allow_loss` or `report_only`.
    pub fn parse(name: &str) -> Option<Self> {
        match name.replace('-', "_").as_str() {
            "strict" => Some(Self::Strict),
            "allow_loss" => Some(Self::AllowLoss),
            "report_only" | "report" => Some(Self::ReportOnly),
            _ => None,
        }
    }

    /// Whether an aspect with `status` rejects the record.
    pub fn rejects(self, status: DiffStatus) -> bool {
        match self {
            Self::Strict => status >= DiffStatus::Unverified,
            Self::AllowLoss => matches!(status, DiffStatus::Changed | DiffStatus::Unverified),
            Self::ReportOnly => false,
        }
    }
}

/// Fields which must survive conversion independently of chemical policy.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct HubRequiredFields {
    /// Require exact title text, including leading and trailing whitespace.
    pub title: bool,
    /// Require the ordered sequence of name/value pairs to match exactly.
    pub properties: bool,
    /// Require finite coordinates with matching lengths and a maximum
    /// component difference of at most 0.001 Å in the same atom order.
    pub coordinates: bool,
}

/// Chemical policy and any additional field preservation requirements.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct HubCheckOptions {
    pub chemical: HubCheckPolicy,
    pub fields: HubRequiredFields,
}

impl From<HubCheckPolicy> for HubCheckOptions {
    fn from(chemical: HubCheckPolicy) -> Self {
        Self {
            chemical,
            fields: HubRequiredFields::default(),
        }
    }
}

impl HubCheckOptions {
    /// Parse a chemical policy optionally followed by `+title`, `+properties`,
    /// and/or `+coordinates`. Each requested field must be preserved.
    pub fn parse(name: &str) -> Option<Self> {
        let mut parts = name.split('+');
        let chemical = HubCheckPolicy::parse(parts.next()?)?;
        let mut fields = HubRequiredFields::default();
        for part in parts {
            let selected = match part {
                "title" => &mut fields.title,
                "properties" => &mut fields.properties,
                "coordinates" => &mut fields.coordinates,
                _ => return None,
            };
            if *selected {
                return None;
            }
            *selected = true;
        }
        Some(Self { chemical, fields })
    }

    fn rejects_field(self, field: &HubFieldCheck) -> bool {
        let required = match field.field {
            "title" => self.fields.title,
            "properties" => self.fields.properties,
            "coordinates" => self.fields.coordinates,
            _ => false,
        };
        required && matches!(field.status, "lost" | "changed" | "unverified")
    }
}

impl serde::Serialize for HubCheckOptions {
    fn serialize<S: serde::Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        let mut name = match self.chemical {
            HubCheckPolicy::Strict => "strict".to_string(),
            HubCheckPolicy::AllowLoss => "allow_loss".to_string(),
            HubCheckPolicy::ReportOnly => "report_only".to_string(),
        };
        if self.fields.title {
            name.push_str("+title");
        }
        if self.fields.properties {
            name.push_str("+properties");
        }
        if self.fields.coordinates {
            name.push_str("+coordinates");
        }
        serializer.serialize_str(&name)
    }
}

/// Additional metadata that can be required without changing the original
/// `HubCheckOptions` struct or the meaning of its graph-only policies.
/// Present values are compared exactly, in their original atom order; this
/// is not a chemical equivalence or spatial-alignment check.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct HubExtraFields {
    pub cell: bool,
    pub formal_charges: bool,
    pub partial_charges: bool,
    pub charge: bool,
    pub multiplicity: bool,
    pub energy: bool,
    pub residues: bool,
    pub dimensionality: bool,
}

/// Backward-compatible chemical and metadata preservation requirements.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct HubCheckSpec {
    pub base: HubCheckOptions,
    pub extra: HubExtraFields,
}

impl From<HubCheckOptions> for HubCheckSpec {
    fn from(base: HubCheckOptions) -> Self {
        Self {
            base,
            extra: HubExtraFields::default(),
        }
    }
}

impl HubCheckSpec {
    /// Parse a chemical policy and independent `+field` requirements.
    pub fn parse(text: &str) -> Option<Self> {
        let mut parts = text.split('+');
        let mut spec = Self::default();
        spec.base.chemical = HubCheckPolicy::parse(parts.next()?)?;
        for part in parts {
            let flag = match part {
                "title" => &mut spec.base.fields.title,
                "properties" => &mut spec.base.fields.properties,
                "coordinates" => &mut spec.base.fields.coordinates,
                "cell" => &mut spec.extra.cell,
                "formal_charges" => &mut spec.extra.formal_charges,
                "partial_charges" => &mut spec.extra.partial_charges,
                "charge" => &mut spec.extra.charge,
                "multiplicity" => &mut spec.extra.multiplicity,
                "energy" => &mut spec.extra.energy,
                "residues" => &mut spec.extra.residues,
                "dimensionality" => &mut spec.extra.dimensionality,
                _ => return None,
            };
            if *flag {
                return None;
            }
            *flag = true;
        }
        Some(spec)
    }

    pub(super) fn rejects_field(self, field: &HubFieldCheck) -> bool {
        let required = match field.field {
            "cell" => self.extra.cell,
            "formal_charges" => self.extra.formal_charges,
            "partial_charges" => self.extra.partial_charges,
            "charge" => self.extra.charge,
            "multiplicity" => self.extra.multiplicity,
            "energy" => self.extra.energy,
            "residues" => self.extra.residues,
            "dimensionality" => self.extra.dimensionality,
            _ => false,
        };
        self.base.rejects_field(field)
            || (required && matches!(field.status, "lost" | "changed" | "unverified"))
    }
}

impl serde::Serialize for HubCheckSpec {
    fn serialize<S: serde::Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        let mut name = serde_json::to_value(self.base)
            .map_err(serde::ser::Error::custom)?
            .as_str()
            .ok_or_else(|| serde::ser::Error::custom("invalid base policy"))?
            .to_string();
        for (enabled, suffix) in [
            (self.extra.cell, "+cell"),
            (self.extra.formal_charges, "+formal_charges"),
            (self.extra.partial_charges, "+partial_charges"),
            (self.extra.charge, "+charge"),
            (self.extra.multiplicity, "+multiplicity"),
            (self.extra.energy, "+energy"),
            (self.extra.residues, "+residues"),
            (self.extra.dimensionality, "+dimensionality"),
        ] {
            if enabled {
                name.push_str(suffix);
            }
        }
        serializer.serialize_str(&name)
    }
}

/// Status of a metadata field after writing and reading a structure.
#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize)]
pub struct HubFieldCheck {
    /// Field name, such as `title`, `coordinates`, `cell`, or `energy`.
    pub field: &'static str,
    /// `preserved`, `lost`, `changed`, `inferred` or `unverified`.
    pub status: &'static str,
    pub detail: String,
}

/// One record of [`hub_convert_checked`].
#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize)]
pub struct HubCheckedRecord {
    /// Zero-based record index in the input.
    pub index: usize,
    /// Record title from the source.
    pub title: String,
    /// The policy accepted the record.
    pub accepted: bool,
    /// Output bytes of this record (also kept for rejected records, so a
    /// caller can inspect them; write only accepted ones).
    #[serde(skip)]
    pub output: Option<Vec<u8>>,
    /// Chemical comparison of source and read-back, when both had a graph.
    pub diff: Option<MolDiff>,
    /// Title, data fields and coordinates.
    pub fields: Vec<HubFieldCheck>,
    /// Why the record could not be converted or compared.
    pub error: Option<String>,
}

impl HubCheckedRecord {
    /// Worst chemical status, or `unverified` when nothing was compared.
    pub fn worst(&self) -> DiffStatus {
        self.diff
            .as_ref()
            .map_or(DiffStatus::Unverified, MolDiff::worst)
    }
}

/// Result of [`hub_convert_checked`].
#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize)]
pub struct HubCheckedConversion {
    pub input_format: &'static str,
    pub output_format: &'static str,
    pub policy: HubCheckPolicy,
    pub records: Vec<HubCheckedRecord>,
    pub accepted: usize,
    pub rejected: usize,
}

impl HubCheckedConversion {
    /// Accepted records' output, concatenated in input order.
    pub fn accepted_output(&self) -> Vec<u8> {
        self.records
            .iter()
            .filter(|r| r.accepted)
            .filter_map(|r| r.output.as_deref())
            .flatten()
            .copied()
            .collect()
    }
}

/// R-group numbers and query conditions, which [`diff_molecules`] does not
/// compare. Reported only when the source has them.
fn query_aspects(
    source: &HubStructure,
    back: &HubStructure,
    a: &Molecule,
    b: &Molecule,
) -> Vec<DiffAspect> {
    let numbers = |m: &Molecule| {
        let mut n: Vec<u16> = m
            .atoms()
            .filter_map(|(i, _)| m.r_group_label(i).and_then(|l| l.number()))
            .collect();
        n.sort_unstable();
        n
    };
    let conditions = |s: &HubStructure| {
        s.properties
            .iter()
            .find(|(k, _)| k == super::cx_records::QUERY_PROPERTY)
            .map(|(_, v)| v.clone())
    };
    let mut out = Vec::new();
    let mut push = |aspect, kept: bool, detail: String| {
        out.push(DiffAspect {
            aspect,
            status: if kept {
                DiffStatus::Preserved
            } else {
                DiffStatus::Lost
            },
            detail: if kept { String::new() } else { detail },
            source_atoms: Vec::new(),
        });
    };
    let before = numbers(a);
    if !before.is_empty() {
        push(
            "r_groups",
            before == numbers(b),
            format!("R-group numbers {before:?}"),
        );
    }
    if let Some(c) = conditions(source) {
        push(
            "query_conditions",
            conditions(back).as_ref() == Some(&c),
            format!("query conditions {c}"),
        );
    }
    out
}

fn field(field: &'static str, status: &'static str, detail: String) -> HubFieldCheck {
    HubFieldCheck {
        field,
        status,
        detail,
    }
}

fn presence(name: &'static str, before: bool, after: bool) -> Option<HubFieldCheck> {
    match (before, after) {
        (true, false) => Some(field(name, "lost", String::new())),
        (false, true) => Some(field(name, "inferred", String::new())),
        _ => None,
    }
}

fn optional_field<T: PartialEq>(
    name: &'static str,
    before: Option<&T>,
    after: Option<&T>,
    valid: bool,
) -> HubFieldCheck {
    if !valid {
        return field(name, "unverified", "invalid field values or length".into());
    }
    if let Some(result) = presence(name, before.is_some(), after.is_some()) {
        return result;
    }
    if before == after {
        field(name, "preserved", String::new())
    } else {
        field(name, "changed", String::new())
    }
}

fn metadata_field_checks(source: &HubStructure, back: &HubStructure, out: &mut Vec<HubFieldCheck>) {
    out.push(optional_field(
        "cell",
        source.cell.as_ref(),
        back.cell.as_ref(),
        [source.cell.as_ref(), back.cell.as_ref()]
            .into_iter()
            .flatten()
            .flat_map(|cell| cell.iter().flatten())
            .all(|value| value.is_finite()),
    ));
    out.push(optional_field(
        "formal_charges",
        source.formal_charges.as_ref(),
        back.formal_charges.as_ref(),
        [source, back].into_iter().all(|s| {
            s.formal_charges
                .as_ref()
                .is_none_or(|values| values.len() == s.atomic_numbers.len())
        }),
    ));
    out.push(optional_field(
        "partial_charges",
        source.partial_charges.as_ref(),
        back.partial_charges.as_ref(),
        [source, back].into_iter().all(|s| {
            s.partial_charges.as_ref().is_none_or(|values| {
                values.len() == s.atomic_numbers.len() && values.iter().all(|v| v.is_finite())
            })
        }),
    ));
    out.push(optional_field(
        "charge",
        source.charge.as_ref(),
        back.charge.as_ref(),
        true,
    ));
    out.push(optional_field(
        "multiplicity",
        source.multiplicity.as_ref(),
        back.multiplicity.as_ref(),
        [source.multiplicity, back.multiplicity]
            .into_iter()
            .flatten()
            .all(|v| v > 0),
    ));
    out.push(optional_field(
        "energy",
        source.energy_hartree.as_ref(),
        back.energy_hartree.as_ref(),
        [source.energy_hartree, back.energy_hartree]
            .into_iter()
            .flatten()
            .all(f64::is_finite),
    ));
    out.push(optional_field(
        "residues",
        source.residues.as_ref(),
        back.residues.as_ref(),
        [source, back].into_iter().all(|s| {
            s.residues
                .as_ref()
                .is_none_or(|values| values.len() == s.atomic_numbers.len())
        }),
    ));
    let dimensionality = presence(
        "dimensionality",
        source.positions.is_some(),
        back.positions.is_some(),
    );
    out.push(dimensionality.unwrap_or_else(|| {
        if source.two_dimensional == back.two_dimensional {
            field("dimensionality", "preserved", String::new())
        } else {
            field("dimensionality", "changed", String::new())
        }
    }));
}

pub(super) fn field_checks(source: &HubStructure, back: &HubStructure) -> Vec<HubFieldCheck> {
    let mut out = Vec::new();
    let title = &source.title;
    out.push(if title == &back.title {
        field("title", "preserved", String::new())
    } else if title.is_empty() {
        field("title", "inferred", back.title.clone())
    } else if back.title.is_empty() {
        field("title", "lost", title.to_string())
    } else {
        field("title", "changed", format!("{title:?} -> {:?}", back.title))
    });
    let data = |s: &HubStructure| -> Vec<(String, String)> {
        let private = |(k, _): &&(String, String)| !super::cx_records::is_private(k);
        s.properties.iter().filter(private).cloned().collect()
    };
    let (source_data, back_data) = (data(source), data(back));
    out.push(if source_data == back_data {
        field("properties", "preserved", String::new())
    } else if back_data.is_empty() {
        field(
            "properties",
            "lost",
            format!("{} fields", source_data.len()),
        )
    } else {
        let mut counts = std::collections::HashMap::new();
        for (name, value) in &back_data {
            *counts.entry((name, value)).or_insert(0usize) += 1;
        }
        let mut missing = 0usize;
        for (name, value) in &source_data {
            match counts.get_mut(&(name, value)) {
                Some(count) if *count > 0 => *count -= 1,
                _ => missing += 1,
            }
        }
        field(
            "properties",
            "changed",
            format!("{missing} fields missing or different; count, values, or order changed"),
        )
    });
    let coords_valid = [source, back].into_iter().all(|structure| {
        structure.positions.as_ref().is_none_or(|positions| {
            positions.len() == structure.atomic_numbers.len()
                && positions.iter().flatten().all(|x| x.is_finite())
        })
    });
    let coords = presence(
        "coordinates",
        source.positions.is_some(),
        back.positions.is_some(),
    );
    out.push(if !coords_valid {
        field(
            "coordinates",
            "unverified",
            "invalid coordinate values or count".into(),
        )
    } else {
        coords.unwrap_or_else(|| {
            let moved = match (&source.positions, &back.positions) {
                (Some(a), Some(b)) if a.len() == b.len() => a
                    .iter()
                    .zip(b)
                    .map(|(p, q)| (0..3).map(|k| (p[k] - q[k]).abs()).fold(0.0, f64::max))
                    .fold(0.0, f64::max),
                (Some(_), Some(_)) => f64::INFINITY,
                _ => 0.0,
            };
            if moved <= 1e-3 {
                field("coordinates", "preserved", String::new())
            } else if moved.is_finite() {
                field("coordinates", "changed", format!("max shift {moved:.4} Å"))
            } else {
                field(
                    "coordinates",
                    "unverified",
                    "coordinate difference overflowed".into(),
                )
            }
        })
    });
    metadata_field_checks(source, back, &mut out);
    out
}

/// Convert and check one structure.
pub fn hub_check_structure(
    index: usize,
    source: &HubStructure,
    output_format: &str,
    options: &HubOptions,
    policy: HubCheckPolicy,
) -> HubCheckedRecord {
    hub_check_structure_with_options(index, source, output_format, options, policy.into())
}

/// Convert and check one structure with optional field preservation requirements.
pub fn hub_check_structure_with_options(
    index: usize,
    source: &HubStructure,
    output_format: &str,
    options: &HubOptions,
    checks: HubCheckOptions,
) -> HubCheckedRecord {
    hub_check_structure_with_spec(index, source, output_format, options, checks.into())
}

/// Check one converted structure with extended metadata requirements.
pub fn hub_check_structure_with_spec(
    index: usize,
    source: &HubStructure,
    output_format: &str,
    options: &HubOptions,
    checks: HubCheckSpec,
) -> HubCheckedRecord {
    let mut record = HubCheckedRecord {
        index,
        title: source.title.clone(),
        accepted: false,
        output: None,
        diff: None,
        fields: Vec::new(),
        error: None,
    };
    let written = match hub_write_bytes(output_format, std::slice::from_ref(source), options) {
        Ok(bytes) => bytes,
        Err(e) => {
            record.error = Some(format!("write: {e}"));
            return record;
        }
    };
    let back = match hub_read_bytes(output_format, &written, options) {
        Ok(back) if back.len() == 1 => back.into_iter().next(),
        Ok(back) => {
            record.error = Some(format!("read-back gave {} records", back.len()));
            None
        }
        Err(e) => {
            record.error = Some(format!("read-back: {e}"));
            None
        }
    };
    record.output = Some(written);
    let Some(back) = back else { return record };
    record.fields = field_checks(source, &back);
    let before = graph::graph(source, options);
    let after = graph::graph(&back, options);
    match (before, after) {
        (Ok(a), Ok(b)) => {
            let mut diff = diff_molecules(&a, &b);
            diff.aspects.extend(query_aspects(source, &back, &a, &b));
            diff.same &= diff.aspects.iter().all(|x| x.status < DiffStatus::Changed);
            record.accepted = !diff
                .aspects
                .iter()
                .any(|x| checks.base.chemical.rejects(x.status))
                && !record
                    .fields
                    .iter()
                    .any(|field| checks.rejects_field(field));
            record.diff = Some(diff);
        }
        (Err(e), _) => {
            record.error = Some(format!("source graph: {e}"));
            record.accepted = checks.base.chemical == HubCheckPolicy::ReportOnly
                && !record
                    .fields
                    .iter()
                    .any(|field| checks.rejects_field(field));
        }
        (_, Err(e)) => {
            record.error = Some(format!("read-back graph: {e}"));
            record.accepted = checks.base.chemical == HubCheckPolicy::ReportOnly
                && !record
                    .fields
                    .iter()
                    .any(|field| checks.rejects_field(field));
        }
    }
    record
}

/// Convert `input` (any readable hub format) to `output_format`, checking
/// every record by writing it alone, reading it back and comparing it with
/// the source. Rejected records are kept in the result with their reasons.
pub fn hub_convert_checked(
    input: &[u8],
    input_format: &str,
    output_format: &str,
    options: &HubOptions,
    policy: HubCheckPolicy,
) -> Result<HubCheckedConversion, HubError> {
    hub_convert_checked_with_options(input, input_format, output_format, options, policy.into())
}

/// Convert records and check the chemical policy and any required fields.
/// The result's `policy` reports the chemical policy. Each record includes the
/// field comparison and the acceptance decision after all requirements.
pub fn hub_convert_checked_with_options(
    input: &[u8],
    input_format: &str,
    output_format: &str,
    options: &HubOptions,
    checks: HubCheckOptions,
) -> Result<HubCheckedConversion, HubError> {
    hub_convert_checked_with_spec(input, input_format, output_format, options, checks.into())
}

/// Convert records with extended metadata preservation requirements.
///
/// The existing result's `policy` field contains only the chemical policy;
/// retain or serialize `checks` separately to record field requirements.
pub fn hub_convert_checked_with_spec(
    input: &[u8],
    input_format: &str,
    output_format: &str,
    options: &HubOptions,
    checks: HubCheckSpec,
) -> Result<HubCheckedConversion, HubError> {
    let out = hub_format(output_format)
        .ok_or_else(|| HubError::UnknownFormat(output_format.to_string()))?;
    if !out.write {
        return Err(HubError::NotWritable(out.id.to_string()));
    }
    if !out.read {
        return Err(HubError::NotReadable(out.id.to_string()));
    }
    let inp = hub_format(input_format)
        .ok_or_else(|| HubError::UnknownFormat(input_format.to_string()))?;
    let structures = hub_read_bytes(inp.id, input, options)?;
    let records: Vec<HubCheckedRecord> = structures
        .iter()
        .enumerate()
        .map(|(i, s)| hub_check_structure_with_spec(i, s, out.id, options, checks))
        .collect();
    let accepted = records.iter().filter(|r| r.accepted).count();
    Ok(HubCheckedConversion {
        input_format: inp.id,
        output_format: out.id,
        policy: checks.base.chemical,
        rejected: records.len() - accepted,
        records,
        accepted,
    })
}
