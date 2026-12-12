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
use crate::chem_diff::{DiffStatus, MolDiff, diff_molecules};

/// Which chemical comparison outcomes reject a record.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum HubChemicalPolicy {
    Strict,
    AllowLoss,
    ReportOnly,
}

/// Fields which must survive conversion, independently of chemical policy.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct HubRequiredFields {
    pub title: bool,
    pub properties: bool,
    pub coordinates: bool,
}

/// Which comparison outcomes reject a record.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum HubCheckPolicy {
    /// Reject changed, lost and unverified chemical aspects (legacy default).
    #[default]
    Strict,
    /// Reject changed and unverified chemical aspects.
    AllowLoss,
    /// Report chemical differences without rejecting them.
    ReportOnly,
    /// Apply a chemical policy and independently require specified fields.
    WithFields {
        chemical: HubChemicalPolicy,
        fields: HubRequiredFields,
    },
}

impl HubCheckPolicy {
    /// Parse a chemical policy optionally followed by `+title`, `+properties`,
    /// and/or `+coordinates`. Each requested field must be preserved.
    pub fn parse(name: &str) -> Option<Self> {
        let normalized = name.replace('-', "_");
        let mut parts = normalized.split('+');
        let base = match parts.next()? {
            "strict" => Self::Strict,
            "allow_loss" => Self::AllowLoss,
            "report_only" | "report" => Self::ReportOnly,
            _ => return None,
        };
        let mut fields = HubRequiredFields::default();
        let mut any = false;
        for part in parts {
            let flag = match part {
                "title" => &mut fields.title,
                "properties" => &mut fields.properties,
                "coordinates" => &mut fields.coordinates,
                _ => return None,
            };
            if *flag {
                return None;
            }
            *flag = true;
            any = true;
        }
        if any {
            Some(Self::WithFields {
                chemical: base.chemical(),
                fields,
            })
        } else {
            Some(base)
        }
    }

    fn chemical(self) -> HubChemicalPolicy {
        match self {
            Self::Strict => HubChemicalPolicy::Strict,
            Self::AllowLoss => HubChemicalPolicy::AllowLoss,
            Self::ReportOnly => HubChemicalPolicy::ReportOnly,
            Self::WithFields { chemical, .. } => chemical,
        }
    }

    /// Whether a chemical aspect rejects the record.
    pub fn rejects(self, status: DiffStatus) -> bool {
        match self.chemical() {
            HubChemicalPolicy::Strict => status >= DiffStatus::Unverified,
            HubChemicalPolicy::AllowLoss => {
                matches!(status, DiffStatus::Changed | DiffStatus::Unverified)
            }
            HubChemicalPolicy::ReportOnly => false,
        }
    }

    fn rejects_field(self, field: &HubFieldCheck) -> bool {
        let Self::WithFields { fields, .. } = self else {
            return false;
        };
        let required = match field.field {
            "title" => fields.title,
            "properties" => fields.properties,
            "coordinates" => fields.coordinates,
            _ => false,
        };
        required && matches!(field.status, "lost" | "changed")
    }
}

impl serde::Serialize for HubCheckPolicy {
    fn serialize<S: serde::Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        let mut name = match self.chemical() {
            HubChemicalPolicy::Strict => "strict".to_string(),
            HubChemicalPolicy::AllowLoss => "allow_loss".to_string(),
            HubChemicalPolicy::ReportOnly => "report_only".to_string(),
        };
        if let Self::WithFields { fields, .. } = self {
            if fields.title {
                name.push_str("+title");
            }
            if fields.properties {
                name.push_str("+properties");
            }
            if fields.coordinates {
                name.push_str("+coordinates");
            }
        }
        serializer.serialize_str(&name)
    }
}

/// Status of a non-chemical field (title, data fields, coordinates).
#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize)]
pub struct HubFieldCheck {
    /// `title`, `properties` or `coordinates`.
    pub field: &'static str,
    /// `preserved`, `lost`, `changed` or `inferred`.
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

pub(super) fn field_checks(source: &HubStructure, back: &HubStructure) -> Vec<HubFieldCheck> {
    let mut out = Vec::new();
    let title = source.title.trim();
    out.push(if title == back.title.trim() {
        field("title", "preserved", String::new())
    } else if back.title.trim().is_empty() {
        field("title", "lost", title.to_string())
    } else {
        field(
            "title",
            "changed",
            format!("{title:?} -> {:?}", back.title.trim()),
        )
    });
    out.push(if source.properties == back.properties {
        field("properties", "preserved", String::new())
    } else if back.properties.is_empty() {
        field(
            "properties",
            "lost",
            format!("{} fields", source.properties.len()),
        )
    } else {
        let missing = source
            .properties
            .iter()
            .filter(|p| !back.properties.contains(p))
            .count();
        field(
            "properties",
            "changed",
            format!("{missing} fields missing or different"),
        )
    });
    let coords = presence(
        "coordinates",
        source.positions.is_some(),
        back.positions.is_some(),
    );
    out.push(coords.unwrap_or_else(|| {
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
            field("coordinates", "changed", "atom count differs".into())
        }
    }));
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
            let diff = diff_molecules(&a, &b);
            record.accepted = !diff.aspects.iter().any(|x| policy.rejects(x.status))
                && !record
                    .fields
                    .iter()
                    .any(|field| policy.rejects_field(field));
            record.diff = Some(diff);
        }
        (Err(e), _) => {
            record.error = Some(format!("source graph: {e}"));
            record.accepted = policy.chemical() == HubChemicalPolicy::ReportOnly
                && !record
                    .fields
                    .iter()
                    .any(|field| policy.rejects_field(field));
        }
        (_, Err(e)) => {
            record.error = Some(format!("read-back graph: {e}"));
            record.accepted = policy.chemical() == HubChemicalPolicy::ReportOnly
                && !record
                    .fields
                    .iter()
                    .any(|field| policy.rejects_field(field));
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
        .map(|(i, s)| hub_check_structure(i, s, out.id, options, policy))
        .collect();
    let accepted = records.iter().filter(|r| r.accepted).count();
    Ok(HubCheckedConversion {
        input_format: inp.id,
        output_format: out.id,
        policy,
        rejected: records.len() - accepted,
        records,
        accepted,
    })
}
