//! MDFF records with opaque atom-type labels and additional numeric columns.
//!
//! No chemical element or physical meaning for the extra columns is inferred.
use serde::{Deserialize, Serialize};
use std::fmt::Write;

use crate::{MdffAtom, MdffRecord, parse_mdff_with_ions, write_mdff_with_ions};

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct MdffLabeledAtom {
    pub type_index: usize,
    pub position: [f64; 3],
    /// Zero or six additional per-atom numeric columns, in source order.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub extra_values: Vec<f64>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct MdffLabeledRecord {
    pub title: String,
    pub cell: [[f64; 3]; 3],
    pub types: Vec<String>,
    pub atoms: Vec<MdffLabeledAtom>,
    pub fractional: bool,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub masses: Option<Vec<f64>>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub charges: Option<Vec<f64>>,
}

fn error(message: &str) -> String {
    format!("MDFF labeled: {message}")
}

fn valid_label(label: &str) -> bool {
    !label.is_empty()
        && label.len() <= 64
        && label
            .bytes()
            .all(|b| b.is_ascii_alphanumeric() || b"_+.-".contains(&b))
}

fn parse_extra_values(fields: &[&str]) -> Result<Vec<f64>, String> {
    let values: Vec<f64> = fields
        .iter()
        .map(|s| {
            s.replace(['d', 'D'], "E")
                .parse()
                .map_err(|_| error("invalid extra value"))
        })
        .collect::<Result<_, _>>()?;
    if values.iter().any(|v| !v.is_finite()) {
        return Err(error("nonfinite extra value"));
    }
    Ok(values)
}

fn expand_type_counts(counts: Vec<usize>, count: usize) -> Result<Vec<usize>, String> {
    let mut expanded = Vec::with_capacity(count);
    for (i, n) in counts.into_iter().enumerate() {
        if n == 0 || n > count.saturating_sub(expanded.len()) {
            return Err(error("invalid type count"));
        }
        expanded.extend(std::iter::repeat_n(i, n));
    }
    if expanded.len() != count {
        return Err(error("type counts do not match atom count"));
    }
    Ok(expanded)
}

/// Read one POSFF/CONTFF and an optional explicitly provided IONS.POT.
pub fn parse_mdff_labeled_with_ions(
    text: &str,
    ions: Option<&str>,
) -> Result<MdffLabeledRecord, String> {
    if text.len() > 16 * 1024 * 1024 || ions.is_some_and(|s| s.len() > 16 * 1024 * 1024) {
        return Err(error("input exceeds byte limit"));
    }
    let lines: Vec<_> = text.lines().take(100_010).collect();
    if lines.len() > 100_009 {
        return Err(error("input line limit exceeded"));
    }
    if lines.len() < 9 {
        return Err(error("incomplete header"));
    }
    let count: usize = lines[0]
        .trim()
        .parse()
        .map_err(|_| error("invalid atom count"))?;
    let type_count: usize = lines[5]
        .trim()
        .parse()
        .map_err(|_| error("invalid type count"))?;
    if count == 0
        || count > 100_000
        || type_count == 0
        || type_count > count
        || lines.len() < 9 + count
    {
        return Err(error("invalid atom or type count"));
    }
    let labels: Vec<_> = lines[6]
        .split_whitespace()
        .take(type_count + 1)
        .map(str::to_owned)
        .collect();
    let counts: Vec<usize> = lines[7]
        .split_whitespace()
        .take(type_count + 1)
        .map(|s| s.parse().map_err(|_| error("invalid type count")))
        .collect::<Result<_, _>>()?;
    if labels.len() != type_count
        || counts.len() != type_count
        || labels.iter().any(|s| !valid_label(s))
    {
        return Err(error("invalid type labels or counts"));
    }
    let expanded = expand_type_counts(counts, count)?;
    let mut normalized = String::new();
    for line in &lines[..6] {
        writeln!(normalized, "{line}").unwrap();
    }
    writeln!(normalized, "{}", vec!["H"; type_count].join(" ")).unwrap();
    writeln!(normalized, "{}\n{}", lines[7], lines[8]).unwrap();
    let mut extras = Vec::with_capacity(count);
    for (line, &type_index) in lines[9..9 + count].iter().zip(&expanded) {
        let fields: Vec<_> = line.split_whitespace().take(11).collect();
        if !matches!(fields.len(), 4 | 10) || fields[0] != labels[type_index] {
            return Err(error("atom label mismatch or unsupported column count"));
        }
        writeln!(normalized, "H {} {} {}", fields[1], fields[2], fields[3]).unwrap();
        extras.push(parse_extra_values(&fields[4..])?);
    }
    if lines[9 + count..]
        .iter()
        .any(|line| !line.trim().is_empty())
    {
        return Err(error("unexpected trailing records"));
    }
    let normalized_ions = ions
        .map(|source| normalize_ions(source, &labels))
        .transpose()?;
    let record = parse_mdff_with_ions(&normalized, normalized_ions.as_deref())?;
    let atoms = record
        .atoms
        .into_iter()
        .zip(extras)
        .map(|(a, extra_values)| MdffLabeledAtom {
            type_index: a.type_index,
            position: a.position,
            extra_values,
        })
        .collect();
    Ok(MdffLabeledRecord {
        title: record.title,
        cell: record.cell,
        types: labels,
        atoms,
        fractional: record.fractional,
        masses: record.masses,
        charges: record.charges,
    })
}

fn normalize_ions(text: &str, labels: &[String]) -> Result<String, String> {
    let mut output = String::new();
    let mut labels_seen = false;
    for line in text.lines() {
        let trimmed = line.trim();
        let possible = if !labels_seen && trimmed.starts_with('!') && !trimmed.contains('=') {
            trimmed.trim_start_matches('!').trim()
        } else {
            line.split('!').next().unwrap_or("").trim()
        };
        if !possible.is_empty() && !possible.contains('=') {
            if labels_seen
                || possible
                    .split_whitespace()
                    .ne(labels.iter().map(String::as_str))
            {
                return Err(error("IONS.POT labels must match atom types"));
            }
            labels_seen = true;
            writeln!(output, "! {}", vec!["H"; labels.len()].join(" ")).unwrap();
        } else {
            writeln!(output, "{line}").unwrap();
        }
    }
    Ok(output)
}

/// Read one POSFF/CONTFF without guessing a companion file.
pub fn parse_mdff_labeled(text: &str) -> Result<MdffLabeledRecord, String> {
    parse_mdff_labeled_with_ions(text, None)
}

/// Write a labeled record and an optional IONS.POT, retaining extra columns.
pub fn write_mdff_labeled_with_ions(
    record: &MdffLabeledRecord,
) -> Result<(String, Option<String>), String> {
    if record.types.iter().any(|s| !valid_label(s)) {
        return Err(error("invalid type label"));
    }
    if record.atoms.iter().any(|a| {
        !matches!(a.extra_values.len(), 0 | 6) || a.extra_values.iter().any(|v| !v.is_finite())
    }) {
        return Err(error("invalid extra numeric columns"));
    }
    let normalized = MdffRecord {
        title: record.title.clone(),
        cell: record.cell,
        types: vec![1; record.types.len()],
        atoms: record
            .atoms
            .iter()
            .map(|a| MdffAtom {
                type_index: a.type_index,
                position: a.position,
            })
            .collect(),
        fractional: record.fractional,
        masses: record.masses.clone(),
        charges: record.charges.clone(),
    };
    let (text, ions) = write_mdff_with_ions(&normalized)?;
    let mut lines: Vec<String> = text.lines().map(str::to_owned).collect();
    lines[6] = record.types.join(" ");
    for (line, atom) in lines[9..].iter_mut().zip(&record.atoms) {
        let position = line
            .strip_prefix("H ")
            .ok_or_else(|| error("internal coordinate encoding"))?;
        let mut replacement = format!("{} {position}", record.types[atom.type_index]);
        for value in &atom.extra_values {
            write!(replacement, " {value}").unwrap();
        }
        *line = replacement;
    }
    let ions = ions.map(|text| {
        let (_, rest) = text.split_once('\n').expect("companion starts with labels");
        format!("! {}\n{rest}", record.types.join(" "))
    });
    let geometry = lines.join("\n") + "\n";
    if geometry.len() > 16 * 1024 * 1024
        || ions.as_ref().is_some_and(|s| s.len() > 16 * 1024 * 1024)
    {
        return Err(error("output exceeds byte limit"));
    }
    Ok((geometry, ions))
}

/// Write a labeled record without silently dropping companion data.
pub fn write_mdff_labeled(record: &MdffLabeledRecord) -> Result<String, String> {
    let (text, ions) = write_mdff_labeled_with_ions(record)?;
    if ions.is_some() {
        return Err(error("IONS.POT data requires companion writer"));
    }
    Ok(text)
}
