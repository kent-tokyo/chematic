//! CASTEP `.castep` output (Open Babel's `castep` format).
//!
//! Open Babel returns only the last structure of a `.castep` file. Here
//! every run (a file may hold several appended runs) becomes a
//! [`CastepRun`] with one [`CastepFrame`] per ionic step, split where
//! CASTEP prints `BFGS: starting iteration`, `BFGS: improving iteration` or
//! `Starting MD iteration` (as ASE does). Each frame has:
//!
//! * the cell from the last `Unit Cell` block (`Real Lattice(A)`) and the
//!   species and fractional coordinates from the last `Cell Contents`
//!   table; a step that does not reprint them keeps the previous ones;
//! * the last value of each energy line (`Final energy, E`,
//!   `Final free energy (E-TS)`, `NB est. 0K energy (E-0.5TS)`,
//!   `Total energy corrected for finite basis set`, dispersion-corrected
//!   variants), eV, under its label as printed;
//! * every force block (`Forces`, `Constrained Forces`,
//!   `Symmetrised Forces`, …) with its title, eV/Å, and the components
//!   marked `(cons'd)`;
//! * the last stress tensor (GPa) and pressure.
//!
//! Positions are Cartesian Å computed from the fractional coordinates.
//! Custom species labels (`Si:1`) are kept. The format has no bonds, and
//! none are invented. There is no writer.

use chematic_core::Element;

#[path = "castep/parse.rs"]
mod parse;
#[cfg(test)]
#[path = "castep/tests.rs"]
mod tests;

pub use parse::{parse_castep_output, parse_castep_output_with_limits};

/// Size limits.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CastepLimits {
    pub max_input_bytes: usize,
    pub max_atoms: usize,
    pub max_frames: usize,
}

impl Default for CastepLimits {
    fn default() -> Self {
        Self {
            max_input_bytes: 1 << 30,
            max_atoms: 1_000_000,
            max_frames: 1_000_000,
        }
    }
}

/// One force table.
#[derive(Debug, Clone, PartialEq)]
pub struct CastepForces {
    /// Title between the asterisks (`Constrained Forces`).
    pub title: String,
    /// eV/Å, one per atom.
    pub values: Vec<[f64; 3]>,
    /// Components printed with `(cons'd)`.
    pub constrained: Vec<[bool; 3]>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct CastepFrame {
    /// 1-based line where the frame starts (the run header or the
    /// iteration line).
    pub line: usize,
    /// Species labels as printed (`Si`, `Si:1`).
    pub labels: Vec<String>,
    pub elements: Vec<Element>,
    pub fractional: Vec<[f64; 3]>,
    /// Cartesian Å.
    pub positions: Vec<[f64; 3]>,
    /// Lattice vectors in Å, rows are a, b, c.
    pub cell: [[f64; 3]; 3],
    /// Energy lines (label as printed before `=`, eV), last value of each.
    pub energies: Vec<(String, f64)>,
    pub forces: Vec<CastepForces>,
    /// GPa.
    pub stress: Option<[[f64; 3]; 3]>,
    /// GPa.
    pub pressure: Option<f64>,
}

impl CastepFrame {
    /// Last value of the energy line labelled `label`.
    pub fn energy(&self, label: &str) -> Option<f64> {
        self.energies
            .iter()
            .find(|(name, _)| name == label)
            .map(|(_, v)| *v)
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct CastepRun {
    /// 1-based line of the `Welcome to … CASTEP version …` banner.
    pub line: usize,
    /// Version as printed (`23.1`).
    pub version: Option<String>,
    pub frames: Vec<CastepFrame>,
    /// `Finalisation time` was printed (the run ended normally).
    pub finished: bool,
}

#[derive(Debug, Clone, PartialEq)]
pub struct CastepOutput {
    pub runs: Vec<CastepRun>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CastepError {
    pub line: usize,
    pub message: String,
}

impl std::fmt::Display for CastepError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        if self.line == 0 {
            write!(f, ".castep: {}", self.message)
        } else {
            write!(f, ".castep line {}: {}", self.line, self.message)
        }
    }
}

impl std::error::Error for CastepError {}

pub(crate) fn error(line: usize, message: impl Into<String>) -> CastepError {
    CastepError {
        line,
        message: message.into(),
    }
}

fn frame_json(frame: &CastepFrame) -> serde_json::Value {
    let energies: serde_json::Map<String, serde_json::Value> = frame
        .energies
        .iter()
        .map(|(k, v)| (k.clone(), serde_json::json!(v)))
        .collect();
    let forces: Vec<_> = frame
        .forces
        .iter()
        .map(|f| {
            serde_json::json!({
                "title": f.title,
                "values": f.values,
                "constrained": f.constrained,
            })
        })
        .collect();
    serde_json::json!({
        "line": frame.line,
        "labels": frame.labels,
        "atomic_numbers": frame.elements.iter().map(|e| e.atomic_number()).collect::<Vec<_>>(),
        "fractional": frame.fractional,
        "positions": frame.positions,
        "cell": frame.cell,
        "energies": energies,
        "forces": forces,
        "stress": frame.stress,
        "pressure": frame.pressure,
    })
}

impl CastepOutput {
    /// JSON used by the Python and WASM bindings: `{"runs": [{"line",
    /// "version", "finished", "frames": [{"line", "labels",
    /// "atomic_numbers", "fractional", "positions", "cell", "energies"
    /// (label → eV), "forces" ([{"title", "values", "constrained"}]),
    /// "stress", "pressure"}]}]}`.
    pub fn to_json(&self) -> serde_json::Value {
        let runs: Vec<_> = self
            .runs
            .iter()
            .map(|run| {
                serde_json::json!({
                    "line": run.line,
                    "version": run.version,
                    "finished": run.finished,
                    "frames": run.frames.iter().map(frame_json).collect::<Vec<_>>(),
                })
            })
            .collect();
        serde_json::json!({ "runs": runs })
    }
}
