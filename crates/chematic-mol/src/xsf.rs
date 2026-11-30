//! XCrySDen structure files (`.xsf`, animated `.axsf`).
//!
//! Open Babel reads XSF and AXSF (read-only). Here a file becomes an
//! editable [`XsfRecord`] that can be written again:
//!
//! * periodicity (`MOLECULE`, `POLYMER`, `SLAB`, `CRYSTAL`, or none for a
//!   bare `ATOMS` molecule) and `ANIMSTEPS`;
//! * `PRIMVEC` / `CONVVEC` cells, global or per animation step;
//! * one frame per `PRIMCOORD` / `ATOMS` section, each atom with its species
//!   token as written (atomic number or symbol), position and optional force;
//! * `BEGIN_INFO` and `BEGIN_BLOCK_DATAGRID_*` blocks, kept verbatim and in
//!   order but not interpreted;
//! * `#` comment lines (their text, not their position).
//!
//! Numbers are kept as source decimal strings and checked finite; XSF
//! positions and cells are Å. [`XsfRecord::frame_geometry`] returns numbers.
//! The format has no bonds, and none are invented. Writing then reading a
//! record gives the same record; the layout is canonical, not the source's.

use serde::{Deserialize, Serialize};

use chematic_core::Element;

#[path = "xsf/parse.rs"]
mod parse;
#[cfg(test)]
#[path = "xsf/tests.rs"]
mod tests;
#[path = "xsf/write.rs"]
mod write;

pub use parse::{parse_xsf, parse_xsf_with_limits};
pub use write::write_xsf;

/// Size limits.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct XsfLimits {
    pub max_input_bytes: usize,
    pub max_atoms: usize,
    pub max_frames: usize,
}

impl Default for XsfLimits {
    fn default() -> Self {
        Self {
            max_input_bytes: 1 << 30,
            max_atoms: 1_000_000,
            max_frames: 1_000_000,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum XsfPeriodicity {
    Molecule,
    Polymer,
    Slab,
    Crystal,
}

impl XsfPeriodicity {
    pub fn keyword(self) -> &'static str {
        match self {
            Self::Molecule => "MOLECULE",
            Self::Polymer => "POLYMER",
            Self::Slab => "SLAB",
            Self::Crystal => "CRYSTAL",
        }
    }
}

/// Three lattice vectors as source decimal tokens (rows are vectors).
pub type XsfVectors = [[String; 3]; 3];

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct XsfAtom {
    /// Atomic number or element symbol, as written.
    pub species: String,
    pub position: [String; 3],
    pub force: Option<[String; 3]>,
}

/// How a frame's atoms were introduced.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub enum XsfCoordinates {
    /// `ATOMS` section (molecules).
    Atoms,
    /// `PRIMCOORD` section; `flag` is the second number of its count line
    /// (always `1` in practice).
    Primcoord { flag: String },
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct XsfFrame {
    /// Animation step number (`PRIMCOORD 3`), `None` in a static file.
    pub step: Option<usize>,
    /// Per-step cell (`PRIMVEC 3`), overriding [`XsfRecord::primvec`].
    pub primvec: Option<XsfVectors>,
    pub convvec: Option<XsfVectors>,
    pub coordinates: XsfCoordinates,
    pub atoms: Vec<XsfAtom>,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct XsfRecord {
    /// Text of `#` comment lines, without the `#`.
    pub comments: Vec<String>,
    pub animsteps: Option<usize>,
    pub periodicity: Option<XsfPeriodicity>,
    /// Cell shared by all frames.
    pub primvec: Option<XsfVectors>,
    pub convvec: Option<XsfVectors>,
    pub frames: Vec<XsfFrame>,
    /// `BEGIN_INFO` / `BEGIN_BLOCK_DATAGRID_*` blocks, verbatim lines
    /// including their BEGIN and END lines.
    pub blocks: Vec<Vec<String>>,
}

/// Numbers for one frame.
#[derive(Debug, Clone, PartialEq)]
pub struct XsfGeometry {
    pub elements: Vec<Element>,
    /// Å.
    pub positions: Vec<[f64; 3]>,
    /// Primitive cell in Å, rows are vectors (frame cell, else global).
    pub cell: Option<[[f64; 3]; 3]>,
    /// Forces as written (XCrySDen uses Hartree/Å), when every atom has one.
    pub forces: Option<Vec<[f64; 3]>>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct XsfError {
    pub line: usize,
    pub message: String,
}

impl std::fmt::Display for XsfError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        if self.line == 0 {
            write!(f, "xsf: {}", self.message)
        } else {
            write!(f, "xsf line {}: {}", self.line, self.message)
        }
    }
}

impl std::error::Error for XsfError {}

pub(crate) fn error(line: usize, message: impl Into<String>) -> XsfError {
    XsfError {
        line,
        message: message.into(),
    }
}

/// Checked finite decimal (plain or exponent form).
pub(crate) fn number(token: &str, line: usize) -> Result<f64, XsfError> {
    let valid = !token.is_empty()
        && token
            .bytes()
            .all(|b| b.is_ascii_digit() || matches!(b, b'+' | b'-' | b'.' | b'e' | b'E'));
    let value: f64 = if valid { token.parse().ok() } else { None }
        .ok_or_else(|| error(line, format!("invalid number '{token}'")))?;
    let mantissa = token.split(['e', 'E']).next().unwrap_or("");
    if !value.is_finite() || (value == 0.0 && mantissa.bytes().any(|b| matches!(b, b'1'..=b'9'))) {
        return Err(error(
            line,
            format!("non-finite or underflowed number '{token}'"),
        ));
    }
    Ok(value)
}

/// Element for an XSF species token (atomic number or symbol, any case).
pub(crate) fn species_element(token: &str) -> Option<Element> {
    if let Ok(z) = token.parse::<u8>() {
        return Element::from_atomic_number(z).filter(|_| z > 0);
    }
    let mut chars = token.chars();
    let first = chars.next()?.to_ascii_uppercase();
    let symbol: String = std::iter::once(first)
        .chain(chars.map(|c| c.to_ascii_lowercase()))
        .collect();
    Element::from_symbol(&symbol)
}

fn vectors(v: &XsfVectors) -> Result<[[f64; 3]; 3], XsfError> {
    let mut out = [[0.0; 3]; 3];
    for (row, tokens) in out.iter_mut().zip(v) {
        for (value, token) in row.iter_mut().zip(tokens) {
            *value = number(token, 0)?;
        }
    }
    Ok(out)
}

impl XsfRecord {
    /// Elements, Å positions, cell and forces of frame `index`.
    pub fn frame_geometry(&self, index: usize) -> Result<XsfGeometry, XsfError> {
        let frame = self
            .frames
            .get(index)
            .ok_or_else(|| error(0, format!("no frame {index}")))?;
        let mut elements = Vec::with_capacity(frame.atoms.len());
        let mut positions = Vec::with_capacity(frame.atoms.len());
        let mut forces = Vec::new();
        for atom in &frame.atoms {
            elements.push(
                species_element(&atom.species)
                    .ok_or_else(|| error(0, format!("unknown species '{}'", atom.species)))?,
            );
            positions.push(triple(&atom.position)?);
            if let Some(force) = &atom.force {
                forces.push(triple(force)?);
            }
        }
        let cell = frame
            .primvec
            .as_ref()
            .or(self.primvec.as_ref())
            .map(vectors)
            .transpose()?;
        let forces =
            (!frame.atoms.is_empty() && forces.len() == frame.atoms.len()).then_some(forces);
        Ok(XsfGeometry {
            elements,
            positions,
            cell,
            forces,
        })
    }
}

fn triple(tokens: &[String; 3]) -> Result<[f64; 3], XsfError> {
    Ok([
        number(&tokens[0], 0)?,
        number(&tokens[1], 0)?,
        number(&tokens[2], 0)?,
    ])
}

/// Strict editable-record JSON: unknown and duplicate keys refuse, and the
/// record must be writable.
pub fn parse_xsf_json(text: &str, limits: &XsfLimits) -> Result<XsfRecord, XsfError> {
    if text.len() > limits.max_input_bytes {
        return Err(error(0, "JSON byte limit exceeded"));
    }
    let value: crate::cjson_record::UniqueValue =
        serde_json::from_str(text).map_err(|e| error(0, e.to_string()))?;
    let record: XsfRecord = serde_json::from_value(value.0).map_err(|e| error(0, e.to_string()))?;
    write::validate(&record, limits)?;
    Ok(record)
}
