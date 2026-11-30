//! Gaussian formatted checkpoint (`.fchk`, `.fch`, `.fck`) files.
//!
//! Open Babel reads formatted checkpoints (read-only); here every section is
//! read into an editable [`FchkRecord`] and written back. Gaussian- and
//! Q-Chem-written files round-trip byte for byte: real numbers keep their
//! source decimal tokens (a 16-digit scalar such as
//! `-7.500228212778517E+01` does not survive an `f64` reformat), character
//! arrays keep their 12-column padding, and the title and job lines are kept
//! verbatim.
//!
//! Typed accessors read the common sections without guessing:
//! [`FchkRecord::atomic_numbers`], [`FchkRecord::coordinates_bohr`],
//! [`FchkRecord::geometry`] (elements and Ångström positions),
//! [`FchkRecord::charge`], [`FchkRecord::multiplicity`],
//! [`FchkRecord::total_energy`] and [`FchkRecord::real_array`] for any other
//! real section (`Mulliken Charges`, `Dipole Moment`, …). A formatted
//! checkpoint has no bonds, so none are invented.
//!
//! # Layout
//!
//! ```text
//! <title, A72>
//! <job type A10, method A30, basis A30>
//! <name A40>   <type>     <scalar>              scalar section
//! <name A40>   <type>   N=<count I12>           array section, then data lines
//! ```
//!
//! Types: `I` integer (scalar `I12`; arrays six `I12` per line), `R` real
//! (scalar `E22.15`; arrays five `E16.8` per line), `C` character (scalar
//! `A12`; arrays five `A12` per line), `L` logical (scalar `L1`; arrays 72
//! per line). Hollerith (`H`) sections are refused.

use serde::{Deserialize, Serialize};

use chematic_core::Element;

#[path = "fchk/parse.rs"]
mod parse;
#[cfg(test)]
#[path = "fchk/tests.rs"]
mod tests;
#[path = "fchk/write.rs"]
mod write;

pub use parse::{parse_fchk, parse_fchk_with_limits};
pub use write::write_fchk;

/// Bohr radius in Ångström used by Gaussian 09/16 (CODATA 2010).
pub const FCHK_BOHR_ANGSTROM: f64 = 0.529_177_210_92;

/// Size limits for reading and writing.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct FchkLimits {
    pub max_input_bytes: usize,
    /// Values in one array section.
    pub max_array_len: usize,
    /// Sections in one file.
    pub max_sections: usize,
}

impl Default for FchkLimits {
    fn default() -> Self {
        Self {
            max_input_bytes: 1 << 30,
            max_array_len: 50_000_000,
            max_sections: 100_000,
        }
    }
}

/// One section value. Reals are source decimal tokens, checked finite.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub enum FchkValue {
    Integer(i64),
    Real(String),
    Character(String),
    Logical(bool),
    IntegerArray(Vec<i64>),
    RealArray(Vec<String>),
    /// 12-column chunks, padding kept.
    CharacterArray(Vec<String>),
    LogicalArray(Vec<bool>),
}

impl FchkValue {
    /// Type letter (`I`, `R`, `C`, `L`).
    pub fn type_code(&self) -> char {
        match self {
            Self::Integer(_) | Self::IntegerArray(_) => 'I',
            Self::Real(_) | Self::RealArray(_) => 'R',
            Self::Character(_) | Self::CharacterArray(_) => 'C',
            Self::Logical(_) | Self::LogicalArray(_) => 'L',
        }
    }

    pub fn is_array(&self) -> bool {
        matches!(
            self,
            Self::IntegerArray(_)
                | Self::RealArray(_)
                | Self::CharacterArray(_)
                | Self::LogicalArray(_)
        )
    }
}

/// One named section, in file order.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct FchkSection {
    /// Section name without the trailing padding of its 40 columns.
    pub name: String,
    pub value: FchkValue,
}

/// A whole formatted checkpoint file.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct FchkRecord {
    /// First line, verbatim.
    pub title: String,
    /// Second line (job type, method, basis), verbatim.
    pub job_line: String,
    pub sections: Vec<FchkSection>,
}

/// Elements and Cartesian positions from a formatted checkpoint.
#[derive(Debug, Clone, PartialEq)]
pub struct FchkGeometry {
    pub elements: Vec<Element>,
    /// Ångström, converted from bohr with [`FCHK_BOHR_ANGSTROM`].
    pub positions: Vec<[f64; 3]>,
}

/// Why a file or record was refused. `line` is 1-based (0 when not tied to
/// a line).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FchkError {
    pub line: usize,
    pub message: String,
}

impl std::fmt::Display for FchkError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        if self.line == 0 {
            write!(f, "fchk: {}", self.message)
        } else {
            write!(f, "fchk line {}: {}", self.line, self.message)
        }
    }
}

impl std::error::Error for FchkError {}

pub(crate) fn error(line: usize, message: impl Into<String>) -> FchkError {
    FchkError {
        line,
        message: message.into(),
    }
}

impl FchkRecord {
    /// First section called `name`.
    pub fn section(&self, name: &str) -> Option<&FchkValue> {
        self.sections
            .iter()
            .find(|section| section.name == name)
            .map(|section| &section.value)
    }

    fn integer(&self, name: &str) -> Result<Option<i64>, FchkError> {
        match self.section(name) {
            None => Ok(None),
            Some(FchkValue::Integer(value)) => Ok(Some(*value)),
            Some(_) => Err(error(
                0,
                format!("section '{name}' is not an integer scalar"),
            )),
        }
    }

    /// `Charge`, if present.
    pub fn charge(&self) -> Result<Option<i64>, FchkError> {
        self.integer("Charge")
    }

    /// `Multiplicity`, if present.
    pub fn multiplicity(&self) -> Result<Option<i64>, FchkError> {
        self.integer("Multiplicity")
    }

    /// `Total Energy` in hartree, if present.
    pub fn total_energy(&self) -> Result<Option<f64>, FchkError> {
        match self.section("Total Energy") {
            None => Ok(None),
            Some(FchkValue::Real(token)) => real_value(token, 0).map(Some),
            Some(_) => Err(error(0, "section 'Total Energy' is not a real scalar")),
        }
    }

    /// Any real array section as numbers, if present.
    pub fn real_array(&self, name: &str) -> Result<Option<Vec<f64>>, FchkError> {
        match self.section(name) {
            None => Ok(None),
            Some(FchkValue::RealArray(tokens)) => tokens
                .iter()
                .map(|token| real_value(token, 0))
                .collect::<Result<_, _>>()
                .map(Some),
            Some(_) => Err(error(0, format!("section '{name}' is not a real array"))),
        }
    }

    /// `Atomic numbers`, if present.
    pub fn atomic_numbers(&self) -> Result<Option<&[i64]>, FchkError> {
        match self.section("Atomic numbers") {
            None => Ok(None),
            Some(FchkValue::IntegerArray(values)) => Ok(Some(values)),
            Some(_) => Err(error(0, "section 'Atomic numbers' is not an integer array")),
        }
    }

    /// `Current cartesian coordinates` grouped per atom, in bohr.
    pub fn coordinates_bohr(&self) -> Result<Option<Vec<[f64; 3]>>, FchkError> {
        let Some(values) = self.real_array("Current cartesian coordinates")? else {
            return Ok(None);
        };
        if values.len() % 3 != 0 {
            return Err(error(
                0,
                "'Current cartesian coordinates' length is not a multiple of 3",
            ));
        }
        Ok(Some(
            values.chunks_exact(3).map(|c| [c[0], c[1], c[2]]).collect(),
        ))
    }

    /// Elements and Ångström positions. Requires `Atomic numbers` and
    /// `Current cartesian coordinates` of matching length; ghost or dummy
    /// atomic numbers (≤ 0) and unknown elements are refused.
    pub fn geometry(&self) -> Result<FchkGeometry, FchkError> {
        let numbers = self
            .atomic_numbers()?
            .ok_or_else(|| error(0, "no 'Atomic numbers' section"))?;
        let coordinates = self
            .coordinates_bohr()?
            .ok_or_else(|| error(0, "no 'Current cartesian coordinates' section"))?;
        if numbers.len() != coordinates.len() {
            return Err(error(
                0,
                format!(
                    "{} atomic numbers but {} coordinate triples",
                    numbers.len(),
                    coordinates.len()
                ),
            ));
        }
        let elements = numbers
            .iter()
            .map(|&z| {
                u8::try_from(z)
                    .ok()
                    .filter(|&z| z > 0)
                    .and_then(Element::from_atomic_number)
                    .ok_or_else(|| error(0, format!("atomic number {z} has no element")))
            })
            .collect::<Result<_, _>>()?;
        let positions = coordinates
            .into_iter()
            .map(|p| p.map(|v| v * FCHK_BOHR_ANGSTROM))
            .collect();
        Ok(FchkGeometry {
            elements,
            positions,
        })
    }
}

/// Strict editable-record JSON: unknown and duplicate keys refuse, and the
/// record must be writable (see [`write_fchk`]).
pub fn parse_fchk_json(text: &str, limits: &FchkLimits) -> Result<FchkRecord, FchkError> {
    if text.len() > limits.max_input_bytes {
        return Err(error(0, "JSON byte limit exceeded"));
    }
    let value: crate::cjson_record::UniqueValue =
        serde_json::from_str(text).map_err(|e| error(0, e.to_string()))?;
    let record: FchkRecord =
        serde_json::from_value(value.0).map_err(|e| error(0, e.to_string()))?;
    write::validate(&record, limits)?;
    Ok(record)
}

/// Checked value of a real token: Fortran `D` exponents are accepted;
/// non-finite values and underflow to zero are refused.
pub(crate) fn real_value(token: &str, line: usize) -> Result<f64, FchkError> {
    let normalized = token.replace(['D', 'd'], "E");
    let digits_ok = !normalized.is_empty()
        && normalized
            .bytes()
            .all(|b| b.is_ascii_digit() || matches!(b, b'+' | b'-' | b'.' | b'E' | b'e'));
    let value: f64 = if digits_ok {
        normalized
            .parse()
            .map_err(|_| error(line, format!("invalid real '{token}'")))?
    } else {
        return Err(error(line, format!("invalid real '{token}'")));
    };
    let mantissa = normalized.split(['e', 'E']).next().unwrap_or("");
    if !value.is_finite() || (value == 0.0 && mantissa.bytes().any(|b| matches!(b, b'1'..=b'9'))) {
        return Err(error(
            line,
            format!("non-finite or underflowed real '{token}'"),
        ));
    }
    Ok(value)
}
