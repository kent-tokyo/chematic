//! Deposited backbone conformation and sheet-strand ranges.

use super::{MmcifMacromolecule, MmcifStructureError, tables};
use crate::ccd::tokens::Token;

const CONFORMATIONS: &str = "struct_conf";
const SHEET_RANGES: &str = "struct_sheet_range";

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MmcifSecondaryStructureKind {
    Helix,
    Strand,
    Turn,
    Other,
}

impl MmcifSecondaryStructureKind {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Helix => "helix",
            Self::Strand => "strand",
            Self::Turn => "turn",
            Self::Other => "other",
        }
    }

    fn from_conformation_type(value: &str) -> Self {
        match value.split('_').next().unwrap_or_default() {
            head if head.eq_ignore_ascii_case("HELX") => Self::Helix,
            head if head.eq_ignore_ascii_case("STRN") => Self::Strand,
            head if head.eq_ignore_ascii_case("TURN") => Self::Turn,
            _ => Self::Other,
        }
    }
}

/// One deposited segment, independent of model-specific atom observations.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MmcifSecondaryStructureRange {
    pub id: String,
    pub kind: MmcifSecondaryStructureKind,
    /// Original struct_conf type, such as HELX_P. Sheet rows have a sheet ID instead.
    pub conformation_type: Option<String>,
    pub sheet_id: Option<String>,
    pub start_label_asym_id: String,
    pub start_label_seq_id: i64,
    pub end_label_asym_id: String,
    pub end_label_seq_id: i64,
}

impl MmcifSecondaryStructureRange {
    /// Membership in an inclusive interval within a single deposited chain.
    pub fn contains(&self, label_asym_id: &str, label_seq_id: i64) -> bool {
        self.start_label_asym_id == label_asym_id
            && self.end_label_asym_id == label_asym_id
            && (self.start_label_seq_id..=self.end_label_seq_id).contains(&label_seq_id)
    }
}

impl MmcifMacromolecule {
    /// Return registered ranges, with conformation rows followed by sheet rows.
    pub fn secondary_structure(&self) -> &[MmcifSecondaryStructureRange] {
        &self.secondary_structure
    }

    /// Return all deposited annotations covering one chain and label position.
    /// An empty iterator means the position has no applicable annotation.
    pub fn secondary_structure_at(
        &self,
        label_asym_id: &str,
        label_seq_id: i64,
    ) -> impl Iterator<Item = &MmcifSecondaryStructureRange> {
        self.secondary_structure()
            .iter()
            .filter(move |range| range.contains(label_asym_id, label_seq_id))
    }
}

pub(super) fn read(
    tokens: &[Token<'_>],
) -> Result<Vec<MmcifSecondaryStructureRange>, MmcifStructureError> {
    let tables = tables::read(tokens, &[CONFORMATIONS, SHEET_RANGES])?;
    let mut ranges = Vec::new();
    for category in [CONFORMATIONS, SHEET_RANGES] {
        if let Some(table) = tables.get(category) {
            for row in table.rows(category) {
                ranges.push(read_range(&row, category)?);
            }
        }
    }
    Ok(ranges)
}

fn read_range(
    row: &tables::Row<'_, '_>,
    category: &str,
) -> Result<MmcifSecondaryStructureRange, MmcifStructureError> {
    let (kind, conformation_type, sheet_id) = if category == CONFORMATIONS {
        let source = row.require("conf_type_id")?;
        (
            MmcifSecondaryStructureKind::from_conformation_type(source),
            Some(source.to_owned()),
            None,
        )
    } else {
        (
            MmcifSecondaryStructureKind::Strand,
            None,
            Some(row.require("sheet_id")?.to_owned()),
        )
    };
    let position = |field| {
        row.require(field)?
            .parse()
            .map_err(|_| tables::invalid(category, field))
    };
    Ok(MmcifSecondaryStructureRange {
        id: row.require("id")?.to_owned(),
        kind,
        conformation_type,
        sheet_id,
        start_label_asym_id: row.require("beg_label_asym_id")?.to_owned(),
        start_label_seq_id: position("beg_label_seq_id")?,
        end_label_asym_id: row.require("end_label_asym_id")?.to_owned(),
        end_label_seq_id: position("end_label_seq_id")?,
    })
}
