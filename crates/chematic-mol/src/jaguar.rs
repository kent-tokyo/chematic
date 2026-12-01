//! Jaguar output geometry and energies (Open Babel's `jout` format).
//!
//! Open Babel returns one structure from a Jaguar log. Here a log becomes a
//! [`JaguarOutput`] with:
//!
//! * one frame per `Input geometry:`, `Symmetrized geometry:`,
//!   `new geometry:` and `final geometry:` table, marked with which it is;
//!   elements come from the atom label (`C1`, `Cl12`);
//! * every `SCFE: SCF energy:` line with its method (`HF`, `DFT(b3lyp)`,
//!   …) and every `Total LMP2 Energy`, in Hartree; each frame has the first
//!   SCF energy printed after it;
//! * `net molecular charge` and `multiplicity`, the version banner,
//!   `Geometry optimization complete`, and whether `Total elapsed time`
//!   (printed at the end of a run) was reached.
//!
//! Coordinates are Å, as printed. The format has no bonds, and none are
//! invented. There is no writer.

use chematic_core::Element;

#[path = "jaguar/parse.rs"]
mod parse;
#[cfg(test)]
#[path = "jaguar/tests.rs"]
mod tests;

pub use parse::{parse_jaguar_output, parse_jaguar_output_with_limits};

/// Size limits.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct JaguarLimits {
    pub max_input_bytes: usize,
    pub max_atoms: usize,
    pub max_frames: usize,
}

impl Default for JaguarLimits {
    fn default() -> Self {
        Self {
            max_input_bytes: 1 << 30,
            max_atoms: 1_000_000,
            max_frames: 1_000_000,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum JaguarFrameSource {
    /// `Input geometry:`.
    Input,
    /// `Symmetrized geometry:` (the input moved to the symmetry frame).
    Symmetrized,
    /// `new geometry:` of an optimization step.
    New,
    /// `final geometry:` after an optimization.
    Final,
}

impl JaguarFrameSource {
    fn name(self) -> &'static str {
        match self {
            Self::Input => "input",
            Self::Symmetrized => "symmetrized",
            Self::New => "new",
            Self::Final => "final",
        }
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct JaguarFrame {
    pub source: JaguarFrameSource,
    /// 1-based line of the title.
    pub line: usize,
    /// Atom labels as printed.
    pub labels: Vec<String>,
    pub elements: Vec<Element>,
    /// Å.
    pub positions: Vec<[f64; 3]>,
    /// First `SCFE: SCF energy:` printed after this table, Hartree.
    pub energy: Option<f64>,
}

/// One `SCFE: SCF energy:` or `Total LMP2 Energy` line.
#[derive(Debug, Clone, PartialEq)]
pub struct JaguarEnergy {
    /// `HF`, `DFT(b3lyp)`, `UHF`, …, or `LMP2`.
    pub method: String,
    pub hartree: f64,
    pub line: usize,
}

#[derive(Debug, Clone, PartialEq)]
pub struct JaguarOutput {
    /// Banner text after `Jaguar version` (`8.3, release 13`).
    pub version: Option<String>,
    pub charge: Option<i32>,
    pub multiplicity: Option<u32>,
    pub frames: Vec<JaguarFrame>,
    pub energies: Vec<JaguarEnergy>,
    /// `Geometry optimization complete` was printed.
    pub optimization_complete: bool,
    /// `Total elapsed time` was printed.
    pub finished: bool,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct JaguarError {
    pub line: usize,
    pub message: String,
}

impl std::fmt::Display for JaguarError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        if self.line == 0 {
            write!(f, "Jaguar output: {}", self.message)
        } else {
            write!(f, "Jaguar output line {}: {}", self.line, self.message)
        }
    }
}

impl std::error::Error for JaguarError {}

pub(crate) fn error(line: usize, message: impl Into<String>) -> JaguarError {
    JaguarError {
        line,
        message: message.into(),
    }
}

impl JaguarOutput {
    /// JSON used by the Python and WASM bindings: `version`, `charge`,
    /// `multiplicity`, `optimization_complete`, `finished`, `energies`
    /// ([{"method", "hartree", "line"}]) and `frames` ([{"source", "line",
    /// "labels", "atomic_numbers", "positions", "energy"}]).
    pub fn to_json(&self) -> serde_json::Value {
        let frames: Vec<_> = self
            .frames
            .iter()
            .map(|f| {
                serde_json::json!({
                    "source": f.source.name(),
                    "line": f.line,
                    "labels": f.labels,
                    "atomic_numbers": f.elements.iter().map(|e| e.atomic_number()).collect::<Vec<_>>(),
                    "positions": f.positions,
                    "energy": f.energy,
                })
            })
            .collect();
        let energies: Vec<_> = self
            .energies
            .iter()
            .map(|e| serde_json::json!({"method": e.method, "hartree": e.hartree, "line": e.line}))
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
