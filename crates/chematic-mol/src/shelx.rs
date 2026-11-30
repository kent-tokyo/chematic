//! SHELX instruction files (`.ins`, `.res`).
//!
//! Open Babel reads SHELX files (read-only). [`parse_shelx`] keeps every
//! physical line, so [`write_shelx`] reproduces the file byte for byte, and
//! interprets what a structure needs:
//!
//! * `TITL`, `CELL` (wavelength and parameters), `ZERR`, `LATT`, `SYMM`,
//!   `SFAC` (short and long form), `FVAR`;
//! * atoms (name, `SFAC` number, fractional x y z, occupancy, U values),
//!   with `=` continuation lines joined, plus the `PART` and `AFIX` in force;
//! * `Q` peaks of a `.res` file are kept apart from atoms.
//!
//! [`ShelxDocument::geometry`] decodes SHELX's fixed (`10 + x`) and
//! free-variable (`10·m + p`) codes with `FVAR`, and converts the
//! asymmetric unit to Cartesian Å (a along x, b in the xy plane). Symmetry
//! operators are returned as written, not applied. The format has no bonds,
//! and none are invented.

use chematic_core::Element;

#[path = "shelx/parse.rs"]
mod parse;
#[cfg(test)]
#[path = "shelx/tests.rs"]
mod tests;

pub use parse::{parse_shelx, parse_shelx_with_limits};

/// Size limits.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ShelxLimits {
    pub max_input_bytes: usize,
    pub max_atoms: usize,
}

impl Default for ShelxLimits {
    fn default() -> Self {
        Self {
            max_input_bytes: 256 << 20,
            max_atoms: 1_000_000,
        }
    }
}

/// `CELL λ a b c α β γ`, as written and as numbers.
#[derive(Debug, Clone, PartialEq)]
pub struct ShelxCell {
    pub wavelength: f64,
    /// a, b, c (Å) and α, β, γ (degrees).
    pub parameters: [f64; 6],
}

/// One atom (or `Q` peak) line, continuation joined.
#[derive(Debug, Clone, PartialEq)]
pub struct ShelxAtom {
    pub name: String,
    /// 1-based index into the `SFAC` list.
    pub sfac: usize,
    /// Fractional coordinates as coded (may carry `10 + x` / free-variable codes).
    pub coded_xyz: [f64; 3],
    /// Occupancy as coded (`11.0` = fixed 1.0; default 11.0).
    pub coded_occupancy: f64,
    /// Remaining numbers: one U(iso) or six U(ij) (as coded).
    pub u: Vec<f64>,
    /// `PART` in force.
    pub part: i32,
    /// `AFIX` in force.
    pub afix: i32,
    /// 1-based physical line where the atom starts.
    pub line: usize,
}

/// A parsed SHELX file: verbatim lines plus the interpreted fields.
#[derive(Debug, Clone, PartialEq)]
pub struct ShelxDocument {
    /// Every physical line, without line terminators.
    pub lines: Vec<String>,
    /// Whether the source ended with a newline.
    pub trailing_newline: bool,
    pub title: Option<String>,
    pub cell: Option<ShelxCell>,
    /// `ZERR` numbers (Z then esds), if present.
    pub zerr: Option<Vec<f64>>,
    /// `LATT` (default 1: centrosymmetric primitive).
    pub latt: i32,
    /// `SYMM` operators as written (identity implied).
    pub symm: Vec<String>,
    /// Element of each `SFAC` entry, in order.
    pub sfac: Vec<Element>,
    /// `FVAR` values: overall scale, then free variables 2, 3, …
    pub fvar: Vec<f64>,
    pub atoms: Vec<ShelxAtom>,
    /// `Q` difference-map peaks.
    pub q_peaks: Vec<ShelxAtom>,
}

/// Decoded asymmetric unit.
#[derive(Debug, Clone, PartialEq)]
pub struct ShelxGeometry {
    pub names: Vec<String>,
    pub elements: Vec<Element>,
    pub fractional: Vec<[f64; 3]>,
    /// Cartesian Å.
    pub positions: Vec<[f64; 3]>,
    pub occupancies: Vec<f64>,
    /// Lattice vectors in Å, rows are a, b, c.
    pub lattice: [[f64; 3]; 3],
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ShelxError {
    pub line: usize,
    pub message: String,
}

impl std::fmt::Display for ShelxError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        if self.line == 0 {
            write!(f, "SHELX: {}", self.message)
        } else {
            write!(f, "SHELX line {}: {}", self.line, self.message)
        }
    }
}

impl std::error::Error for ShelxError {}

pub(crate) fn error(line: usize, message: impl Into<String>) -> ShelxError {
    ShelxError {
        line,
        message: message.into(),
    }
}

/// The source text, byte for byte (line terminators normalized to `\n`).
pub fn write_shelx(document: &ShelxDocument) -> String {
    let mut out = document.lines.join("\n");
    if document.trailing_newline {
        out.push('\n');
    }
    out
}

fn atom_json(atom: &ShelxAtom) -> serde_json::Value {
    serde_json::json!({
        "name": atom.name,
        "sfac": atom.sfac,
        "coded_xyz": atom.coded_xyz,
        "coded_occupancy": atom.coded_occupancy,
        "u": atom.u,
        "part": atom.part,
        "afix": atom.afix,
        "line": atom.line,
    })
}

impl ShelxDocument {
    /// Interpreted fields as JSON (used by the Python and WASM bindings):
    /// `title`, `cell`, `zerr`, `latt`, `symm`, `sfac` (symbols), `fvar`,
    /// `atoms`, `q_peaks`.
    pub fn to_json(&self) -> serde_json::Value {
        serde_json::json!({
            "title": self.title,
            "cell": self.cell.as_ref().map(|c| serde_json::json!({
                "wavelength": c.wavelength,
                "parameters": c.parameters,
            })),
            "zerr": self.zerr,
            "latt": self.latt,
            "symm": self.symm,
            "sfac": self.sfac.iter().map(|e| e.symbol()).collect::<Vec<_>>(),
            "fvar": self.fvar,
            "atoms": self.atoms.iter().map(atom_json).collect::<Vec<_>>(),
            "q_peaks": self.q_peaks.iter().map(atom_json).collect::<Vec<_>>(),
        })
    }

    /// [`Self::geometry`] as JSON: `names`, `atomic_numbers`, `fractional`,
    /// `positions` (Å), `occupancies`, `lattice`.
    pub fn geometry_json(&self) -> Result<serde_json::Value, ShelxError> {
        let g = self.geometry()?;
        Ok(serde_json::json!({
            "names": g.names,
            "atomic_numbers": g.elements.iter().map(|e| e.atomic_number()).collect::<Vec<_>>(),
            "fractional": g.fractional,
            "positions": g.positions,
            "occupancies": g.occupancies,
            "lattice": g.lattice,
        }))
    }

    /// Decode a SHELX coded value: `10·m + p` with `|p| < 5`. `m = 0` is a
    /// refined value, `m = ±1` fixed `p`, `|m| ≥ 2` `p·fv(m)` (or
    /// `p·(fv − 1)` for negative `m`).
    pub fn decode(&self, coded: f64, line: usize) -> Result<f64, ShelxError> {
        let m = (coded / 10.0).round();
        let p = coded - 10.0 * m;
        if m == 0.0 || p.abs() > 5.0 {
            return Ok(coded);
        }
        let k = m.abs() as usize;
        if k == 1 {
            return Ok(p);
        }
        let fv = *self.fvar.get(k - 1).ok_or_else(|| {
            error(
                line,
                format!(
                    "free variable {k} is used but FVAR has {} values",
                    self.fvar.len()
                ),
            )
        })?;
        Ok(if m > 0.0 { p * fv } else { p * (fv - 1.0) })
    }

    /// Lattice vectors (rows) in Å from `CELL`.
    pub fn lattice(&self) -> Result<[[f64; 3]; 3], ShelxError> {
        let cell = self
            .cell
            .as_ref()
            .ok_or_else(|| error(0, "no CELL instruction"))?;
        let [a, b, c, alpha, beta, gamma] = cell.parameters;
        let (ca, cb, cg) = (
            alpha.to_radians().cos(),
            beta.to_radians().cos(),
            gamma.to_radians().cos(),
        );
        let sg = gamma.to_radians().sin();
        let cx = c * cb;
        let cy = c * (ca - cb * cg) / sg;
        let cz2 = c * c - cx * cx - cy * cy;
        if !(a > 0.0 && b > 0.0 && c > 0.0 && sg.abs() > 1e-12 && cz2 > 0.0) {
            return Err(error(0, "CELL does not describe a valid cell"));
        }
        Ok([[a, 0.0, 0.0], [b * cg, b * sg, 0.0], [cx, cy, cz2.sqrt()]])
    }

    /// Decoded asymmetric unit (atoms only, not `Q` peaks).
    pub fn geometry(&self) -> Result<ShelxGeometry, ShelxError> {
        let lattice = self.lattice()?;
        let mut geometry = ShelxGeometry {
            names: Vec::new(),
            elements: Vec::new(),
            fractional: Vec::new(),
            positions: Vec::new(),
            occupancies: Vec::new(),
            lattice,
        };
        for atom in &self.atoms {
            let element = *self.sfac.get(atom.sfac.wrapping_sub(1)).ok_or_else(|| {
                error(
                    atom.line,
                    format!("SFAC number {} is out of range", atom.sfac),
                )
            })?;
            let mut f = [0.0; 3];
            for (value, coded) in f.iter_mut().zip(atom.coded_xyz) {
                *value = self.decode(coded, atom.line)?;
            }
            let position = [0, 1, 2]
                .map(|k| f[0] * lattice[0][k] + f[1] * lattice[1][k] + f[2] * lattice[2][k]);
            geometry.names.push(atom.name.clone());
            geometry.elements.push(element);
            geometry.fractional.push(f);
            geometry.positions.push(position);
            geometry
                .occupancies
                .push(self.decode(atom.coded_occupancy, atom.line)?);
        }
        Ok(geometry)
    }
}
