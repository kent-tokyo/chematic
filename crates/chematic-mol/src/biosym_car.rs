//! Biosym / Materials Studio CAR files (Open Babel's `car`), read and
//! write.
//!
//! A [`BiosymCarRecord`] keeps the archive header (`!BIOSYM archive 3`,
//! `PBC=ON|OFF|2D`, title, `!DATE` line), the `PBC a b c alpha beta gamma
//! (group)` cell line of periodic files, and the atoms of each molecule
//! (`end` closes a molecule): name, position (Å, Cartesian), residue name
//! and number, force-field potential type, element column and partial
//! charge. Open Babel 3.1 reads CAR files but cannot write them; LAMMPS
//! `msi2lmp` and Materials Studio read the writer's output.
//!
//! The reader splits atom lines by whitespace, so the 1997 Discover layout
//! and the Materials Studio layout both read; the writer uses the Materials
//! Studio columns and rewrites those files byte for byte.

use chematic_core::Element;
use serde::{Deserialize, Serialize};

#[path = "biosym_car/parse.rs"]
mod parse;
#[cfg(test)]
#[path = "biosym_car/tests.rs"]
mod tests;
#[path = "biosym_car/write.rs"]
mod write;

pub use parse::{parse_biosym_car, parse_biosym_car_with_limits};
pub use write::write_biosym_car;

/// Size limits.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct BiosymCarLimits {
    pub max_input_bytes: usize,
    pub max_atoms: usize,
}

impl Default for BiosymCarLimits {
    fn default() -> Self {
        Self {
            max_input_bytes: 256 << 20,
            max_atoms: 1_000_000,
        }
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct BiosymCarCell {
    /// Å.
    pub lengths: [f64; 3],
    /// Degrees.
    pub angles: [f64; 3],
    /// Text inside the parentheses after the angles (`P1`), if any.
    pub space_group: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct BiosymCarAtom {
    pub name: String,
    /// Å.
    pub position: [f64; 3],
    pub residue_name: String,
    /// Residue number column, as text.
    pub residue_number: String,
    /// Force-field potential type (`c`, `h+`, `oap1`, `xx`).
    pub potential_type: String,
    /// Element column as written (`C`, `Al`, `AL`).
    pub element: String,
    pub charge: f64,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct BiosymCarRecord {
    /// Text after `!BIOSYM archive` (`3`).
    pub archive: String,
    /// Text after `PBC=` (`ON`, `OFF`, `2D`).
    pub pbc: String,
    pub title: String,
    /// Text after `!DATE`, if the line is present.
    pub date: Option<String>,
    pub cell: Option<BiosymCarCell>,
    /// Atoms of each molecule, in file order.
    pub molecules: Vec<Vec<BiosymCarAtom>>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BiosymCarError {
    pub line: usize,
    pub message: String,
}

impl std::fmt::Display for BiosymCarError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        if self.line == 0 {
            write!(f, "CAR: {}", self.message)
        } else {
            write!(f, "CAR line {}: {}", self.line, self.message)
        }
    }
}

impl std::error::Error for BiosymCarError {}

pub(crate) fn error(line: usize, message: impl Into<String>) -> BiosymCarError {
    BiosymCarError {
        line,
        message: message.into(),
    }
}

/// Element of a CAR element column, ignoring case (`C`, `Al`, `AL`); `None`
/// for `Xx` and unknown symbols.
pub fn biosym_car_element(symbol: &str) -> Option<Element> {
    let mut chars = symbol.chars();
    let first = chars.next()?.to_ascii_uppercase();
    let rest = chars.as_str().to_ascii_lowercase();
    Element::from_symbol(&format!("{first}{rest}"))
}

impl BiosymCarRecord {
    /// JSON used by the Python and WASM bindings: the record's fields plus
    /// `atomic_numbers`, one list per molecule (null where the element
    /// column names no element).
    pub fn to_json(&self) -> serde_json::Value {
        let mut value = serde_json::to_value(self).unwrap_or(serde_json::Value::Null);
        let numbers: Vec<Vec<Option<u8>>> = self
            .molecules
            .iter()
            .map(|m| {
                m.iter()
                    .map(|a| biosym_car_element(&a.element).map(Element::atomic_number))
                    .collect()
            })
            .collect();
        value["atomic_numbers"] = serde_json::json!(numbers);
        value
    }

    /// Read a record from the JSON [`BiosymCarRecord::to_json`] writes
    /// (`atomic_numbers` is ignored).
    pub fn from_json(json: &str) -> Result<Self, BiosymCarError> {
        let mut value: serde_json::Value =
            serde_json::from_str(json).map_err(|e| error(0, e.to_string()))?;
        if let Some(map) = value.as_object_mut() {
            map.remove("atomic_numbers");
        }
        serde_json::from_value(value).map_err(|e| error(0, e.to_string()))
    }
}
