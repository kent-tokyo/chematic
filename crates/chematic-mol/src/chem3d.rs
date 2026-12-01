//! Chem3D Cartesian files (Open Babel's `c3d1` and `c3d2`), read and write.
//!
//! The two formats share one layout: an atom count line, then per atom a
//! symbol, serial, position (Å), Chem3D atom type number and neighbor
//! serials. They differ only in the type numbering (`c3d1` uses MM2 types,
//! `c3d2` Chem3D's own), which is kept as the number in the file.
//!
//! The writer uses the columns Open Babel writes, so its files rewrite byte
//! for byte. The reader splits fields by whitespace (tabs and CRLF files
//! from other programs read too). As in Open Babel, the first number after
//! the coordinates is the type and the rest are neighbors; a line may end
//! after the coordinates. A neighbor serial of 0 means none and is dropped.

use chematic_core::Element;
use serde::{Deserialize, Serialize};

#[path = "chem3d/parse.rs"]
mod parse;
#[cfg(test)]
#[path = "chem3d/tests.rs"]
mod tests;
#[path = "chem3d/write.rs"]
mod write;

pub use parse::{parse_chem3d, parse_chem3d_with_limits};
pub use write::write_chem3d;

/// Size limits.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Chem3dLimits {
    pub max_input_bytes: usize,
    pub max_atoms: usize,
}

impl Default for Chem3dLimits {
    fn default() -> Self {
        Self {
            max_input_bytes: 256 << 20,
            max_atoms: 1_000_000,
        }
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Chem3dAtom {
    /// Element symbol column as written (`C`, `Cu`, `Na`).
    pub symbol: String,
    pub serial: u32,
    /// Å.
    pub position: [f64; 3],
    /// Chem3D atom type number (MM2 for `c3d1`, Chem3D for `c3d2`); `None`
    /// on a line that ends after the coordinates.
    pub atom_type: Option<i64>,
    /// Neighbor serials (zeros dropped).
    pub neighbors: Vec<u32>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Chem3dRecord {
    /// Text after the atom count on the first line, verbatim.
    pub header_rest: String,
    pub atoms: Vec<Chem3dAtom>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Chem3dError {
    pub line: usize,
    pub message: String,
}

impl std::fmt::Display for Chem3dError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        if self.line == 0 {
            write!(f, "Chem3D: {}", self.message)
        } else {
            write!(f, "Chem3D line {}: {}", self.line, self.message)
        }
    }
}

impl std::error::Error for Chem3dError {}

pub(crate) fn error(line: usize, message: impl Into<String>) -> Chem3dError {
    Chem3dError {
        line,
        message: message.into(),
    }
}

/// Element of a symbol column: its leading letters when they are an
/// element symbol in exact case (`C`, `Cu`, `C12` → C); `None` otherwise.
pub fn chem3d_symbol_element(symbol: &str) -> Option<Element> {
    let end = symbol
        .find(|c: char| !c.is_ascii_alphabetic())
        .unwrap_or(symbol.len());
    Element::from_symbol(&symbol[..end])
}

impl Chem3dRecord {
    /// Bonds as atom index pairs (0-based, lower first, file order), from
    /// the neighbor lists. Neighbor lists need not be symmetric; each pair
    /// is listed once.
    pub fn bonds(&self) -> Vec<[usize; 2]> {
        let index: std::collections::HashMap<u32, usize> = self
            .atoms
            .iter()
            .enumerate()
            .map(|(i, a)| (a.serial, i))
            .collect();
        let mut seen = std::collections::HashSet::new();
        let mut bonds = Vec::new();
        for (i, a) in self.atoms.iter().enumerate() {
            for n in &a.neighbors {
                if let Some(&j) = index.get(n) {
                    let pair = [i.min(j), i.max(j)];
                    if i != j && seen.insert(pair) {
                        bonds.push(pair);
                    }
                }
            }
        }
        bonds
    }

    /// JSON used by the Python and WASM bindings: the record's fields plus
    /// `atomic_numbers` (null where the symbol names no element) and
    /// `bonds` (0-based index pairs).
    pub fn to_json(&self) -> serde_json::Value {
        let mut value = serde_json::to_value(self).unwrap_or(serde_json::Value::Null);
        let numbers: Vec<Option<u8>> = self
            .atoms
            .iter()
            .map(|a| chem3d_symbol_element(&a.symbol).map(Element::atomic_number))
            .collect();
        value["atomic_numbers"] = serde_json::json!(numbers);
        value["bonds"] = serde_json::json!(self.bonds());
        value
    }

    /// Read a record from the JSON [`Chem3dRecord::to_json`] writes
    /// (`atomic_numbers` and `bonds` are ignored).
    pub fn from_json(json: &str) -> Result<Self, Chem3dError> {
        let mut value: serde_json::Value =
            serde_json::from_str(json).map_err(|e| error(0, e.to_string()))?;
        if let Some(map) = value.as_object_mut() {
            map.remove("atomic_numbers");
            map.remove("bonds");
        }
        serde_json::from_value(value).map_err(|e| error(0, e.to_string()))
    }
}
