//! Alchemy molecule files (Open Babel's `alc`), read and write.
//!
//! An [`AlchemyRecord`] keeps the header counts line, and per atom its
//! serial, Alchemy atom type (`C3`, `CAR`, `NPL3`, `O2`, `CL`, `Si`, …),
//! position (Å) and charge, and per bond its serial, atoms and kind
//! (`SINGLE`, `DOUBLE`, `TRIPLE`, `AROMATIC`). The writer uses the column
//! layout Open Babel writes, so its files rewrite byte for byte.
//!
//! [`alchemy_type_element`] gives the element of a type: the type itself
//! when it is a symbol (`Si`, `CL`, `BR`), else its first letter when that
//! is an element followed by a hybridization suffix (`C3`, `CAR`, `NPL3`,
//! `SO`, `SO2`, `N3+`). `DU` (dummy) and `LP` (lone pair) have none.

use chematic_core::Element;
use serde::{Deserialize, Serialize};

#[path = "alchemy/parse.rs"]
mod parse;
#[cfg(test)]
#[path = "alchemy/tests.rs"]
mod tests;
#[path = "alchemy/write.rs"]
mod write;

pub use parse::{parse_alchemy, parse_alchemy_with_limits};
pub use write::write_alchemy;

/// Size limits.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct AlchemyLimits {
    pub max_input_bytes: usize,
    pub max_atoms: usize,
    pub max_bonds: usize,
}

impl Default for AlchemyLimits {
    fn default() -> Self {
        Self {
            max_input_bytes: 256 << 20,
            max_atoms: 1_000_000,
            max_bonds: 4_000_000,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "UPPERCASE")]
pub enum AlchemyBondKind {
    Single,
    Double,
    Triple,
    Aromatic,
}

impl AlchemyBondKind {
    pub fn keyword(self) -> &'static str {
        match self {
            Self::Single => "SINGLE",
            Self::Double => "DOUBLE",
            Self::Triple => "TRIPLE",
            Self::Aromatic => "AROMATIC",
        }
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct AlchemyAtom {
    pub serial: u32,
    pub atom_type: String,
    /// Å.
    pub position: [f64; 3],
    pub charge: f64,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct AlchemyBond {
    pub serial: u32,
    /// Atom serials.
    pub atoms: [u32; 2],
    pub kind: AlchemyBondKind,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct AlchemyRecord {
    /// The `CHARGES` count of the header.
    pub charges: u32,
    /// Text after `CHARGES` on the header line, verbatim.
    pub header_rest: String,
    pub atoms: Vec<AlchemyAtom>,
    pub bonds: Vec<AlchemyBond>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AlchemyError {
    pub line: usize,
    pub message: String,
}

impl std::fmt::Display for AlchemyError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        if self.line == 0 {
            write!(f, "Alchemy: {}", self.message)
        } else {
            write!(f, "Alchemy line {}: {}", self.line, self.message)
        }
    }
}

impl std::error::Error for AlchemyError {}

pub(crate) fn error(line: usize, message: impl Into<String>) -> AlchemyError {
    AlchemyError {
        line,
        message: message.into(),
    }
}

/// Element of an Alchemy atom type (see the module docs); `None` for `DU`,
/// `LP` and unknown types.
pub fn alchemy_type_element(atom_type: &str) -> Option<Element> {
    let base = atom_type.trim_end_matches(['+', '-']);
    if let Some(e) = Element::from_symbol(base) {
        return Some(e);
    }
    let bytes = base.as_bytes();
    if bytes.len() == 2 && bytes.iter().all(u8::is_ascii_uppercase) {
        let title = format!("{}{}", &base[..1], base[1..].to_ascii_lowercase());
        if let Some(e) = Element::from_symbol(&title) {
            return (!matches!(base, "DU" | "LP")).then_some(e);
        }
        // Not an element: an element plus a one-letter suffix, as the
        // sulfoxide type `SO`.
    }
    let rest = base.get(1..)?;
    let first = Element::from_symbol(base.get(..1)?)?;
    let suffix = rest.starts_with(|c: char| c.is_ascii_digit())
        || ["AR", "PL3", "AM", "O2", "O"].contains(&rest);
    suffix.then_some(first)
}

impl AlchemyRecord {
    /// JSON used by the Python and WASM bindings: the record's fields plus
    /// `atomic_numbers` (null where the type names no element).
    pub fn to_json(&self) -> serde_json::Value {
        let mut value = serde_json::to_value(self).unwrap_or(serde_json::Value::Null);
        let numbers: Vec<Option<u8>> = self
            .atoms
            .iter()
            .map(|a| alchemy_type_element(&a.atom_type).map(Element::atomic_number))
            .collect();
        value["atomic_numbers"] = serde_json::json!(numbers);
        value
    }

    /// Read a record from the JSON [`AlchemyRecord::to_json`] writes
    /// (`atomic_numbers` is ignored).
    pub fn from_json(json: &str) -> Result<Self, AlchemyError> {
        let mut value: serde_json::Value =
            serde_json::from_str(json).map_err(|e| error(0, e.to_string()))?;
        if let Some(map) = value.as_object_mut() {
            map.remove("atomic_numbers");
        }
        serde_json::from_value(value).map_err(|e| error(0, e.to_string()))
    }
}
