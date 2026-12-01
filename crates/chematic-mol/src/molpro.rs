//! Molpro output geometry and energies (Open Babel's `mpo` format).
//!
//! Open Babel returns one structure from a Molpro output. Here an output
//! becomes a [`MolproOutput`] with:
//!
//! * one frame per `ATOMIC COORDINATES` table (bohr, with the nuclear
//!   charge column) and per `Current geometry (xyz format, in Angstrom)`
//!   block (each optimization point, with the `ENERGY=` of its comment);
//! * every `!<method> STATE <n> Energy` and `!<method> total energy` line
//!   (Hartree), with the method and state;
//! * charge and multiplicity from the first `NUMBER OF ELECTRONS: a+ b-`
//!   line (charge = Σ nuclear charges − a − b, multiplicity = a − b + 1),
//!   the version, `END OF GEOMETRY OPTIMIZATION`, and whether the run
//!   ended (`Variable memory released` or `Molpro calculation terminated`).
//!
//! Elements come from the atom label (`C`, `C1`, `CL2`). Coordinates are Å
//! (bohr converted with the CODATA 2018 0.529177210903 Å). The format has
//! no bonds, and none are invented. There is no writer.

use chematic_core::Element;

#[path = "molpro/parse.rs"]
mod parse;
#[cfg(test)]
#[path = "molpro/tests.rs"]
mod tests;

pub use parse::{parse_molpro_output, parse_molpro_output_with_limits};

/// Bohr radius used for `ATOMIC COORDINATES` (Å).
pub const MOLPRO_BOHR_ANGSTROM: f64 = 0.529_177_210_903;

/// Size limits.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct MolproLimits {
    pub max_input_bytes: usize,
    pub max_atoms: usize,
    pub max_frames: usize,
}

impl Default for MolproLimits {
    fn default() -> Self {
        Self {
            max_input_bytes: 1 << 30,
            max_atoms: 1_000_000,
            max_frames: 1_000_000,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MolproFrameSource {
    /// `ATOMIC COORDINATES` (bohr).
    AtomicCoordinates,
    /// `Current geometry (xyz format, in Angstrom)`.
    CurrentGeometry,
}

#[derive(Debug, Clone, PartialEq)]
pub struct MolproFrame {
    pub source: MolproFrameSource,
    /// 1-based line of the title.
    pub line: usize,
    pub labels: Vec<String>,
    pub elements: Vec<Element>,
    /// Nuclear charge column of `ATOMIC COORDINATES` (empty otherwise).
    pub nuclear_charges: Vec<f64>,
    /// Å.
    pub positions: Vec<[f64; 3]>,
    /// `ENERGY=` of a `Current geometry` comment, Hartree.
    pub energy: Option<f64>,
}

/// One `!RHF STATE 1.1 Energy -76.02` or `!MP2 total energy -76.2` line.
#[derive(Debug, Clone, PartialEq)]
pub struct MolproEnergy {
    /// Text after `!` (`RHF`, `RKS`, `CCSD(T)`, `MP4(SDTQ)`, …).
    pub method: String,
    /// `1.1` for `STATE` lines.
    pub state: Option<String>,
    pub hartree: f64,
    pub line: usize,
}

#[derive(Debug, Clone, PartialEq)]
pub struct MolproOutput {
    /// `2012.1` from the `Version` banner line.
    pub version: Option<String>,
    pub charge: Option<i32>,
    pub multiplicity: Option<u32>,
    pub frames: Vec<MolproFrame>,
    pub energies: Vec<MolproEnergy>,
    /// `END OF GEOMETRY OPTIMIZATION` was printed.
    pub optimization_complete: bool,
    /// `Variable memory released` or `Molpro calculation terminated` was
    /// printed.
    pub finished: bool,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MolproError {
    pub line: usize,
    pub message: String,
}

impl std::fmt::Display for MolproError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        if self.line == 0 {
            write!(f, "Molpro output: {}", self.message)
        } else {
            write!(f, "Molpro output line {}: {}", self.line, self.message)
        }
    }
}

impl std::error::Error for MolproError {}

pub(crate) fn error(line: usize, message: impl Into<String>) -> MolproError {
    MolproError {
        line,
        message: message.into(),
    }
}

impl MolproOutput {
    /// JSON used by the Python and WASM bindings: `version`, `charge`,
    /// `multiplicity`, `optimization_complete`, `finished`, `energies`
    /// ([{"method", "state", "hartree", "line"}]) and `frames` ([{"source"
    /// (`atomic_coordinates` / `current_geometry`), "line", "labels",
    /// "atomic_numbers", "nuclear_charges", "positions", "energy"}]).
    pub fn to_json(&self) -> serde_json::Value {
        let frames: Vec<_> = self
            .frames
            .iter()
            .map(|f| {
                serde_json::json!({
                    "source": match f.source {
                        MolproFrameSource::AtomicCoordinates => "atomic_coordinates",
                        MolproFrameSource::CurrentGeometry => "current_geometry",
                    },
                    "line": f.line,
                    "labels": f.labels,
                    "atomic_numbers": f.elements.iter().map(|e| e.atomic_number()).collect::<Vec<_>>(),
                    "nuclear_charges": f.nuclear_charges,
                    "positions": f.positions,
                    "energy": f.energy,
                })
            })
            .collect();
        let energies: Vec<_> = self
            .energies
            .iter()
            .map(|e| {
                serde_json::json!({
                    "method": e.method, "state": e.state, "hartree": e.hartree, "line": e.line,
                })
            })
            .collect();
        serde_json::json!({
            "version": self.version,
            "charge": self.charge,
            "multiplicity": self.multiplicity,
            "optimization_complete": self.optimization_complete,
            "finished": self.finished,
            "energies": energies,
            "frames": frames,
        })
    }
}
