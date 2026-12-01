//! CCDC CSSR crystal-structure files (Open Babel's `cssr`), read and write.
//!
//! A [`CssrRecord`] keeps what the file states: cell lengths and angles,
//! the space-group text after `SPGR =`, the two title lines, whether
//! coordinates are fractional (flag 0) or orthogonal Å (flag 1), and per
//! atom its serial, label, coordinates, up to eight neighbor serials and
//! charge. Columns are read as whitespace-separated fields, so the fixed
//! CCDC layout, RASPA, Zeo++ and pymatgen files all read.
//!
//! The element is reported only when the label's leading letters are an
//! element symbol in its own letter case (`O`, `Si12`, `Zn_a`); force-field
//! labels such as `Mof_Ob` give none rather than a guess. Neighbor lists are
//! connectivity only; CSSR has no bond orders.

use chematic_core::Element;
use serde::{Deserialize, Serialize};

#[path = "cssr/parse.rs"]
mod parse;
#[cfg(test)]
#[path = "cssr/tests.rs"]
mod tests;
#[path = "cssr/write.rs"]
mod write;

pub use parse::{parse_cssr, parse_cssr_with_limits};
pub use write::write_cssr;

/// Size limits.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CssrLimits {
    pub max_input_bytes: usize,
    pub max_atoms: usize,
}

impl Default for CssrLimits {
    fn default() -> Self {
        Self {
            max_input_bytes: 256 << 20,
            max_atoms: 1_000_000,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum CssrCoordinates {
    /// Flag 0.
    Fractional,
    /// Flag 1: orthogonal Å.
    Cartesian,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CssrAtom {
    pub serial: u32,
    pub label: String,
    /// Fractional or Å, as [`CssrRecord::coordinates`] says.
    pub position: [f64; 3],
    /// Neighbor serials in file order, zeros dropped.
    pub neighbors: Vec<u32>,
    pub charge: Option<f64>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CssrRecord {
    /// a, b, c (Å).
    pub cell_lengths: [f64; 3],
    /// α, β, γ (degrees).
    pub cell_angles: [f64; 3],
    /// Text after `SPGR =` up to `OPT` or the end of the line.
    pub space_group: Option<String>,
    /// Text after the atom count and flag on line 3.
    pub title: String,
    /// Line 4.
    pub title2: String,
    pub coordinates: CssrCoordinates,
    pub atoms: Vec<CssrAtom>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CssrError {
    pub line: usize,
    pub message: String,
}

impl std::fmt::Display for CssrError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        if self.line == 0 {
            write!(f, "CSSR: {}", self.message)
        } else {
            write!(f, "CSSR line {}: {}", self.line, self.message)
        }
    }
}

impl std::error::Error for CssrError {}

pub(crate) fn error(line: usize, message: impl Into<String>) -> CssrError {
    CssrError {
        line,
        message: message.into(),
    }
}

/// Element of a label whose leading letters are a symbol in its own case
/// (`O`, `Si12`, `Zn_a`); `None` for `Mof_Ob`, `OW`, `X1`.
pub fn cssr_label_element(label: &str) -> Option<Element> {
    let letters: String = label
        .chars()
        .take_while(char::is_ascii_alphabetic)
        .collect();
    Element::from_symbol(&letters)
}

impl CssrRecord {
    /// Atom positions in Å: Cartesian files as stored, fractional ones
    /// through the cell with a along x and b in the xy plane.
    pub fn cartesian_positions(&self) -> Vec<[f64; 3]> {
        match self.coordinates {
            CssrCoordinates::Cartesian => self.atoms.iter().map(|a| a.position).collect(),
            CssrCoordinates::Fractional => {
                let m = cell_matrix(self.cell_lengths, self.cell_angles);
                self.atoms
                    .iter()
                    .map(|a| {
                        let [u, v, w] = a.position;
                        [0, 1, 2].map(|k| u * m[0][k] + v * m[1][k] + w * m[2][k])
                    })
                    .collect()
            }
        }
    }

    /// JSON used by the Python and WASM bindings: the record's fields plus
    /// `atomic_numbers` (null where the label names no element) and
    /// `cartesian_positions`.
    pub fn to_json(&self) -> serde_json::Value {
        let mut value = serde_json::to_value(self).unwrap_or(serde_json::Value::Null);
        let numbers: Vec<Option<u8>> = self
            .atoms
            .iter()
            .map(|a| cssr_label_element(&a.label).map(Element::atomic_number))
            .collect();
        value["atomic_numbers"] = serde_json::json!(numbers);
        value["cartesian_positions"] = serde_json::json!(self.cartesian_positions());
        value
    }

    /// Read a record from the JSON [`CssrRecord::to_json`] writes (extra
    /// keys `atomic_numbers` and `cartesian_positions` are ignored).
    pub fn from_json(json: &str) -> Result<Self, CssrError> {
        let mut value: serde_json::Value =
            serde_json::from_str(json).map_err(|e| error(0, e.to_string()))?;
        if let Some(map) = value.as_object_mut() {
            map.remove("atomic_numbers");
            map.remove("cartesian_positions");
        }
        serde_json::from_value(value).map_err(|e| error(0, e.to_string()))
    }
}

/// Rows a, b, c of the cell (Å).
fn cell_matrix(lengths: [f64; 3], angles: [f64; 3]) -> [[f64; 3]; 3] {
    let [a, b, c] = lengths;
    let [alpha, beta, gamma] = angles.map(f64::to_radians);
    let (cb, cg, ca) = (beta.cos(), gamma.cos(), alpha.cos());
    let sg = gamma.sin();
    let cx = c * cb;
    let cy = c * (ca - cb * cg) / sg;
    let cz = (c * c - cx * cx - cy * cy).max(0.0).sqrt();
    [[a, 0.0, 0.0], [b * cg, b * sg, 0.0], [cx, cy, cz]]
}
