//! ADF output geometry and energies (Open Babel's `adfout` format).
//!
//! Open Babel returns one structure from an ADF output. Here an output
//! becomes an [`AdfOutput`] with:
//!
//! * the `ATOMS` table (Å, with the nuclear charge column; the element is
//!   the label before any `.`, as in `C.dz`);
//! * one frame per `Coordinates (Cartesian)` table of a geometry
//!   optimization, the one after `Final Geometry` marked as such;
//! * every `Total Bonding Energy:` line (Hartree; the indented repeat in
//!   the energy summary is skipped) and each optimization step's energy
//!   (`Energy … new :` in 2007, `current energy` in 2013);
//! * the last `Net Charge:` line and the `Spin polar:` line after it
//!   (multiplicity = |spin polarization| + 1, 1 without one), the version
//!   banner, `Geometry CONVERGED` (2013: `Geometry Convergence after Step
//!   n ** CONVERGED **`), and whether `NORMAL TERMINATION` was
//!   printed after the `ATOMS` table.
//!
//! An ADF output usually begins with the fragment (atom) runs; their
//! tables are not the molecule's and are skipped by starting from `ATOMS`.
//! Coordinates are Å, as printed. The format has no bonds, and none are
//! invented. There is no writer.

use chematic_core::Element;

#[path = "adf/parse.rs"]
mod parse;
#[cfg(test)]
#[path = "adf/tests.rs"]
mod tests;

pub use parse::{parse_adf_output, parse_adf_output_with_limits};

/// Size limits.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct AdfLimits {
    pub max_input_bytes: usize,
    pub max_atoms: usize,
    pub max_frames: usize,
}

impl Default for AdfLimits {
    fn default() -> Self {
        Self {
            max_input_bytes: 1 << 30,
            max_atoms: 1_000_000,
            max_frames: 1_000_000,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AdfFrameSource {
    /// The `ATOMS` input table.
    Atoms,
    /// A `Coordinates (Cartesian)` optimization step.
    Step,
    /// The `Coordinates (Cartesian)` table after `Final Geometry`.
    Final,
}

#[derive(Debug, Clone, PartialEq)]
pub struct AdfFrame {
    pub source: AdfFrameSource,
    /// 1-based line of the title.
    pub line: usize,
    /// Å.
    pub positions: Vec<[f64; 3]>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct AdfOutput {
    /// `2013.01` from the banner.
    pub version: Option<String>,
    /// Labels of the `ATOMS` table (`C`, `C.dz`).
    pub labels: Vec<String>,
    pub elements: Vec<Element>,
    /// `Nucl` charge column of `ATOMS`.
    pub nuclear_charges: Vec<f64>,
    pub charge: Option<i32>,
    pub multiplicity: Option<u32>,
    pub frames: Vec<AdfFrame>,
    /// `Total Bonding Energy:` values, Hartree, with their lines.
    pub bonding_energies: Vec<(usize, f64)>,
    /// Geometry-step energies (`new :` / `current energy`), Hartree, with
    /// their lines.
    pub step_energies: Vec<(usize, f64)>,
    /// `Geometry CONVERGED` or `Geometry Convergence after Step n **
    /// CONVERGED **` was printed.
    pub geometry_converged: bool,
    /// `NORMAL TERMINATION` was printed after the `ATOMS` table.
    pub finished: bool,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AdfError {
    pub line: usize,
    pub message: String,
}

impl std::fmt::Display for AdfError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        if self.line == 0 {
            write!(f, "ADF output: {}", self.message)
        } else {
            write!(f, "ADF output line {}: {}", self.line, self.message)
        }
    }
}

impl std::error::Error for AdfError {}

pub(crate) fn error(line: usize, message: impl Into<String>) -> AdfError {
    AdfError {
        line,
        message: message.into(),
    }
}

impl AdfOutput {
    /// JSON used by the Python and WASM bindings: `version`, `labels`,
    /// `atomic_numbers`, `nuclear_charges`, `charge`, `multiplicity`,
    /// `geometry_converged`, `finished`, `bonding_energies` and
    /// `step_energies` ([{"line", "hartree"}]) and `frames` ([{"source" (`atoms` / `step` / `final`),
    /// "line", "positions"}]).
    pub fn to_json(&self) -> serde_json::Value {
        let frames: Vec<_> = self
            .frames
            .iter()
            .map(|f| {
                serde_json::json!({
                    "source": match f.source {
                        AdfFrameSource::Atoms => "atoms",
                        AdfFrameSource::Step => "step",
                        AdfFrameSource::Final => "final",
                    },
                    "line": f.line,
                    "positions": f.positions,
                })
            })
            .collect();
        let energies: Vec<_> = self
            .bonding_energies
            .iter()
            .map(|(line, hartree)| serde_json::json!({"line": line, "hartree": hartree}))
            .collect();
        let steps: Vec<_> = self
            .step_energies
            .iter()
            .map(|(line, hartree)| serde_json::json!({"line": line, "hartree": hartree}))
            .collect();
        serde_json::json!({
            "version": self.version,
            "labels": self.labels,
            "atomic_numbers": self.elements.iter().map(|e| e.atomic_number()).collect::<Vec<_>>(),
            "nuclear_charges": self.nuclear_charges,
            "charge": self.charge,
            "multiplicity": self.multiplicity,
            "geometry_converged": self.geometry_converged,
            "finished": self.finished,
            "bonding_energies": energies,
            "step_energies": steps,
            "frames": frames,
        })
    }
}
