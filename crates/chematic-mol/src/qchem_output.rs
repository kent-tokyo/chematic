//! Q-Chem output geometry (Open Babel's `qcout` format).
//!
//! Open Babel returns one structure from a Q-Chem log. Here a log becomes a
//! [`QchemOutput`] with:
//!
//! * one frame per `Standard Nuclear Orientation` block (Å or bohr), with
//!   the element symbols as printed and the last
//!   `Total energy in the final basis set` (Hartree) printed for it;
//! * every such SCF energy, the optimization's `Final energy is` and
//!   whether `OPTIMIZATION CONVERGED` was printed;
//! * charge and multiplicity from the first `$molecule` section of the
//!   echoed input (absent when it says `read`), the version from the
//!   banner and whether the run ended normally.
//!
//! The format has no bonds, and none are invented. There is no writer.

use chematic_core::Element;

#[path = "qchem_output/parse.rs"]
mod parse;
#[cfg(test)]
#[path = "qchem_output/tests.rs"]
mod tests;

pub use parse::{parse_qchem_output, parse_qchem_output_with_limits};

/// Q-Chem's bohr radius (Å), used for `(Bohr)` orientation blocks.
pub const QCHEM_BOHR_ANGSTROM: f64 = 0.529_177_210_92;

/// Size limits.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct QchemLimits {
    pub max_input_bytes: usize,
    pub max_atoms: usize,
    pub max_frames: usize,
}

impl Default for QchemLimits {
    fn default() -> Self {
        Self {
            max_input_bytes: 1 << 30,
            max_atoms: 1_000_000,
            max_frames: 1_000_000,
        }
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct QchemFrame {
    /// 1-based line of the `Standard Nuclear Orientation` header.
    pub line: usize,
    pub elements: Vec<Element>,
    /// Å.
    pub positions: Vec<[f64; 3]>,
    /// Last `Total energy in the final basis set` printed for this frame.
    pub energy: Option<f64>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct QchemOutput {
    /// Banner version (`5.4 (devel)`).
    pub version: Option<String>,
    pub charge: Option<i32>,
    pub multiplicity: Option<u32>,
    pub frames: Vec<QchemFrame>,
    /// Every `Total energy in the final basis set`, Hartree.
    pub scf_energies: Vec<f64>,
    /// `Final energy is` of a geometry optimization, Hartree.
    pub final_energy: Option<f64>,
    pub optimization_converged: bool,
    /// `Thank you very much for using Q-Chem` was printed.
    pub finished: bool,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct QchemError {
    pub line: usize,
    pub message: String,
}

impl std::fmt::Display for QchemError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        if self.line == 0 {
            write!(f, "Q-Chem output: {}", self.message)
        } else {
            write!(f, "Q-Chem output line {}: {}", self.line, self.message)
        }
    }
}

impl std::error::Error for QchemError {}

pub(crate) fn error(line: usize, message: impl Into<String>) -> QchemError {
    QchemError {
        line,
        message: message.into(),
    }
}

impl QchemOutput {
    /// JSON used by the Python and WASM bindings: `version`, `charge`,
    /// `multiplicity`, `scf_energies`, `final_energy`,
    /// `optimization_converged`, `finished` and `frames`
    /// ([{"line", "atomic_numbers", "positions", "energy"}]).
    pub fn to_json(&self) -> serde_json::Value {
        let frames: Vec<_> = self
            .frames
            .iter()
            .map(|f| {
                serde_json::json!({
                    "line": f.line,
                    "atomic_numbers": f.elements.iter().map(|e| e.atomic_number()).collect::<Vec<_>>(),
                    "positions": f.positions,
                    "energy": f.energy,
                })
            })
            .collect();
        serde_json::json!({
            "version": self.version,
            "charge": self.charge,
            "multiplicity": self.multiplicity,
            "scf_energies": self.scf_energies,
            "final_energy": self.final_energy,
            "optimization_converged": self.optimization_converged,
            "finished": self.finished,
            "frames": frames,
        })
    }
}
