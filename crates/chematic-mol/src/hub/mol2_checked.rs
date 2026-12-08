//! Checked MOL2 output for any hub input: every record is read back and its
//! canonical identity compared with the source before it is returned.
//!
//! Each record tries, in order: the ordinary hub MOL2 text (kept when it
//! reads back unchanged), a screened 3D MOL2 conformer, and a 2D V2000 MOL
//! block. The record says which one was used and why earlier ones were not.

use super::{HubError, HubOptions, HubStructure, graph, hub_read, hub_write};

/// Settings for [`hub_convert_to_mol2_checked`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct HubMol2CheckOptions {
    /// First ETKDG seed for the screened 3D MOL2 step (non-negative).
    pub random_seed: i32,
    /// Embedding attempts for the 3D step (1 to 16).
    pub max_seeds: usize,
    /// Write a checked V2000 MOL block when no checked MOL2 is available.
    /// When off, such a record is refused instead.
    pub allow_mol_fallback: bool,
}

impl Default for HubMol2CheckOptions {
    fn default() -> Self {
        Self {
            random_seed: 42,
            max_seeds: 2,
            allow_mol_fallback: true,
        }
    }
}

/// One record of a checked MOL2 conversion.
#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize)]
pub struct HubCheckedMol2Record {
    /// Zero-based record index in the input.
    pub index: usize,
    /// `mol2`, `mol` (V2000) or `None` when the record was refused.
    pub format: Option<&'static str>,
    /// `plain_mol2` (the ordinary hub output), `mol2_3d` (screened 3D
    /// conformer), `mol_v2000`, or `None` when refused.
    pub method: Option<&'static str>,
    /// Output text of this record, absent when refused.
    pub text: Option<String>,
    /// Canonical isomeric SMILES of the source record, or `None` when the
    /// source has no canonical identity (for example query bonds); such a
    /// record is refused.
    pub expected_identity: Option<String>,
    /// Canonical SMILES read back from the ordinary MOL2 text, or `None`
    /// when that text could not be written or read.
    pub plain_mol2_identity: Option<String>,
    /// Whether the ordinary MOL2 text reads back to the source identity.
    /// `false` means an unchecked conversion would have lost or changed
    /// something covered by canonical identity, such as stereo.
    pub plain_mol2_preserved: bool,
    /// Why the ordinary MOL2 was not used and, on fallback or refusal, why
    /// each later step was not used. `None` for `plain_mol2`.
    pub reason: Option<String>,
}

/// Result of [`hub_convert_to_mol2_checked`].
#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize)]
pub struct HubCheckedMol2Conversion {
    /// The concatenated MOL2 file when every record is MOL2; otherwise
    /// `None`, and the per-record texts must be used.
    pub text: Option<String>,
    pub records: Vec<HubCheckedMol2Record>,
    /// Records written as MOL2 (plain or 3D).
    pub mol2_records: usize,
    /// Records written as V2000 MOL instead of MOL2.
    pub mol_records: usize,
    /// Records with no checked output.
    pub refused_records: usize,
    /// Records whose ordinary MOL2 would not read back unchanged.
    pub plain_mol2_losses: usize,
}

fn mol2_identity(text: &str) -> Result<String, String> {
    chematic_smiles::rdkit::rdkit_mol_from_mol2_block_with_charge_fallback(text, true, true, true)
        .map(|m| m.smiles)
        .map_err(|e| e.to_string())
}

fn v2000_checked(structure: &HubStructure, expected: &str) -> Result<String, String> {
    // The writer lays out a structure without coordinates; a 3D structure
    // keeps its coordinates.
    let options = HubOptions::default();
    let text =
        hub_write("mol", std::slice::from_ref(structure), &options).map_err(|e| e.to_string())?;
    let back = hub_read("mol", &text, &options).map_err(|e| e.to_string())?;
    let back = back.first().ok_or("read-back returned no molecule")?;
    let back = graph::graph(back, &options)?;
    let actual = chematic_smiles::rdkit_canonical_smiles(&back)
        .map_err(|e| format!("read-back identity: {e}"))?;
    same_identity(expected, &actual)?;
    Ok(text)
}

fn same_identity(expected: &str, actual: &str) -> Result<(), String> {
    if actual == expected {
        return Ok(());
    }
    Err(format!(
        "read-back identity differs: expected {expected}, got {actual}"
    ))
}

fn write_error(message: String) -> HubError {
    HubError::Write {
        format: "mol2".into(),
        message,
    }
}

/// The ordinary MOL2 text and its read-back identity.
fn plain_mol2(structure: &HubStructure, options: &HubOptions) -> Result<(String, String), String> {
    let text =
        hub_write("mol2", std::slice::from_ref(structure), options).map_err(|e| e.to_string())?;
    mol2_identity(&text).map(|identity| (text, identity))
}

fn check_record(
    index: usize,
    structure: &HubStructure,
    options: &HubOptions,
    check: &HubMol2CheckOptions,
) -> HubCheckedMol2Record {
    let mut record = HubCheckedMol2Record {
        index,
        format: None,
        method: None,
        text: None,
        expected_identity: None,
        plain_mol2_identity: None,
        plain_mol2_preserved: false,
        reason: None,
    };
    let expected = graph::graph(structure, options).and_then(|source| {
        chematic_smiles::rdkit_canonical_smiles(&source).map_err(|e| e.to_string())
    });
    let expected = match expected {
        Ok(expected) => expected,
        Err(e) => {
            record.reason = Some(format!("source identity: {e}"));
            return record;
        }
    };
    record.expected_identity = Some(expected.clone());
    let mut reasons = Vec::new();
    match plain_mol2(structure, options) {
        Ok((text, actual)) => {
            let same = same_identity(&expected, &actual);
            record.plain_mol2_identity = Some(actual);
            if let Err(e) = same {
                reasons.push(format!("plain MOL2 {e}"));
            } else {
                record.plain_mol2_preserved = true;
                (record.format, record.method) = (Some("mol2"), Some("plain_mol2"));
                record.text = Some(text);
                return record;
            }
        }
        Err(e) => reasons.push(format!("plain MOL2 read-back: {e}")),
    }
    let embedded = if expected.contains('.') {
        Err("disconnected structures are not embedded".to_string())
    } else {
        super::hub_smiles_to_mol2_3d_checked(&expected, check.random_seed, check.max_seeds)
            .map_err(|e| e.to_string())
    };
    match embedded {
        Ok(text) => {
            (record.format, record.method) = (Some("mol2"), Some("mol2_3d"));
            record.text = Some(text);
            record.reason = Some(reasons.join("; "));
            return record;
        }
        Err(e) => reasons.push(format!("3D MOL2: {e}")),
    }
    let fallback = if check.allow_mol_fallback {
        v2000_checked(structure, &expected)
    } else {
        Err("fallback disabled".to_string())
    };
    match fallback {
        Ok(text) => {
            (record.format, record.method) = (Some("mol"), Some("mol_v2000"));
            record.text = Some(text);
        }
        Err(e) => reasons.push(format!("V2000 MOL: {e}")),
    }
    record.reason = Some(reasons.join("; "));
    record
}

/// Convert to MOL2 and check every record's read-back identity.
///
/// Each record is first written as the ordinary [`hub_write`] MOL2 and read
/// back with chematic's RDKit-compatible MOL2 reader. When its canonical
/// isomeric SMILES equals the source's, that text is kept. Otherwise a
/// screened 3D MOL2 conformer is generated from the source identity (new
/// coordinates; titles and per-atom fields are not carried over), and if
/// that is also rejected, a V2000 MOL block written from the source is
/// checked with chematic's MOL reader. The record names the format, the
/// method, and the reason for each rejected step.
///
/// The checks are in-process: another reader can still interpret the text
/// differently. Properties outside canonical identity (atom maps, residue
/// fields, partial charges) are not compared.
pub fn hub_convert_to_mol2_checked(
    text: &str,
    input_format: &str,
    options: &HubOptions,
    check: &HubMol2CheckOptions,
) -> Result<HubCheckedMol2Conversion, HubError> {
    if !(1..=16).contains(&check.max_seeds)
        || check.random_seed < 0
        || check
            .random_seed
            .checked_mul(check.max_seeds as i32)
            .is_none()
    {
        return Err(write_error("invalid 3D seed schedule".into()));
    }
    let structures = hub_read(input_format, text, options)?;
    let records = structures
        .iter()
        .enumerate()
        .map(|(i, s)| check_record(i, s, options, check))
        .collect::<Vec<_>>();
    let count = |f: Option<&str>| records.iter().filter(|r| r.format == f).count();
    let (mol2_records, mol_records, refused_records) =
        (count(Some("mol2")), count(Some("mol")), count(None));
    let text = (mol2_records == records.len() && !records.is_empty()).then(|| {
        records
            .iter()
            .filter_map(|r| r.text.as_deref())
            .collect::<String>()
    });
    Ok(HubCheckedMol2Conversion {
        text,
        plain_mol2_losses: records.iter().filter(|r| !r.plain_mol2_preserved).count(),
        records,
        mol2_records,
        mol_records,
        refused_records,
    })
}
