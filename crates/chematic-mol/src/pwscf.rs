//! Quantum ESPRESSO `pw.x` output (Open Babel's `pwscf` format).
//!
//! Open Babel returns only the last geometry of a `pw.x` output. Here every
//! configuration of every run is kept, in order:
//!
//! * the starting structure from the run header (`celldm(1)`, `crystal
//!   axes`, `positions (alat units)`);
//! * each `ATOMIC_POSITIONS` card printed during `relax`, `vc-relax` or
//!   `md`, with the `CELL_PARAMETERS` card printed before it, in any of the
//!   `alat`, `bohr`, `angstrom` and `crystal` units;
//! * the results printed after a configuration and before the next one: the
//!   last `!` / `!!` total energy (Ry), forces (Ry/bohr) and total stress
//!   (Ry/bohr³, the more precise of the two printed columns).
//!
//! Positions and cells are converted to Å with QE's Bohr radius
//! (0.529177210903 Å). Atom labels (`Fe1`, `O_up`) are kept next to their
//! element. The format has no bonds, and none are invented. There is no
//! writer: a `pw.x` output is a log, not an input.

use chematic_core::Element;

#[path = "pwscf/parse.rs"]
mod parse;
#[cfg(test)]
#[path = "pwscf/tests.rs"]
mod tests;

pub use parse::{parse_pwscf_output, parse_pwscf_output_with_limits};

/// QE `BOHR_RADIUS_ANGS` (CODATA 2018).
pub const PWSCF_BOHR_ANGSTROM: f64 = 0.529_177_210_903;

/// Size limits.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PwscfLimits {
    pub max_input_bytes: usize,
    pub max_atoms: usize,
    pub max_frames: usize,
}

impl Default for PwscfLimits {
    fn default() -> Self {
        Self {
            max_input_bytes: 1 << 30,
            max_atoms: 1_000_000,
            max_frames: 1_000_000,
        }
    }
}

/// Where a configuration was printed.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PwscfFrameSource {
    /// The run header (input structure).
    Header,
    /// An `ATOMIC_POSITIONS` card during the run.
    Step,
    /// The `ATOMIC_POSITIONS` card between `Begin final coordinates` and
    /// `End final coordinates`.
    Final,
}

#[derive(Debug, Clone, PartialEq)]
pub struct PwscfFrame {
    pub source: PwscfFrameSource,
    /// 1-based line of the header or card.
    pub line: usize,
    /// Atom labels as printed (`Fe1`).
    pub labels: Vec<String>,
    pub elements: Vec<Element>,
    /// Cartesian Å.
    pub positions: Vec<[f64; 3]>,
    /// Lattice vectors in Å, rows are a1, a2, a3.
    pub cell: [[f64; 3]; 3],
    /// Last total energy printed for this configuration, Ry.
    pub energy_ry: Option<f64>,
    /// Ry/bohr, one per atom.
    pub forces: Option<Vec<[f64; 3]>>,
    /// Total stress, Ry/bohr³ (1 Ry/bohr³ = 147 105.08 kbar).
    pub stress: Option<[[f64; 3]; 3]>,
}

impl PwscfFrame {
    /// Whether any energy, force or stress was printed for this frame.
    pub fn has_results(&self) -> bool {
        self.energy_ry.is_some() || self.forces.is_some() || self.stress.is_some()
    }
}

/// One `pw.x` run (a file may hold several).
#[derive(Debug, Clone, PartialEq)]
pub struct PwscfRun {
    /// `Program PWSCF v.7.3 starts on …` → `v.7.3`.
    pub version: Option<String>,
    /// `celldm(1)`, bohr.
    pub alat_bohr: f64,
    pub frames: Vec<PwscfFrame>,
    /// `Final energy` / `Final enthalpy` of a relaxation, Ry.
    pub final_energy_ry: Option<f64>,
    pub final_enthalpy_ry: Option<f64>,
    /// `JOB DONE.` was printed.
    pub job_done: bool,
}

#[derive(Debug, Clone, PartialEq)]
pub struct PwscfOutput {
    pub runs: Vec<PwscfRun>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PwscfError {
    pub line: usize,
    pub message: String,
}

impl std::fmt::Display for PwscfError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        if self.line == 0 {
            write!(f, "pw.x output: {}", self.message)
        } else {
            write!(f, "pw.x output line {}: {}", self.line, self.message)
        }
    }
}

impl std::error::Error for PwscfError {}

pub(crate) fn error(line: usize, message: impl Into<String>) -> PwscfError {
    PwscfError {
        line,
        message: message.into(),
    }
}

/// Element for a QE atom label: the leading letters (at most two), tried as
/// a two-letter then a one-letter symbol (`Fe1` → Fe, `O_up` → O, `Hx` → H).
pub fn pwscf_label_element(label: &str) -> Option<Element> {
    let letters: Vec<char> = label
        .chars()
        .take_while(char::is_ascii_alphabetic)
        .take(2)
        .collect();
    let first = letters.first()?.to_ascii_uppercase();
    if let Some(&second) = letters.get(1) {
        let two: String = [first, second.to_ascii_lowercase()].iter().collect();
        if let Some(element) = Element::from_symbol(&two) {
            return Some(element);
        }
    }
    Element::from_symbol(&first.to_string())
}

fn frame_json(frame: &PwscfFrame) -> serde_json::Value {
    serde_json::json!({
        "source": match frame.source {
            PwscfFrameSource::Header => "header",
            PwscfFrameSource::Step => "step",
            PwscfFrameSource::Final => "final",
        },
        "line": frame.line,
        "labels": frame.labels,
        "atomic_numbers": frame.elements.iter().map(|e| e.atomic_number()).collect::<Vec<_>>(),
        "positions": frame.positions,
        "cell": frame.cell,
        "energy_ry": frame.energy_ry,
        "forces": frame.forces,
        "stress": frame.stress,
    })
}

impl PwscfOutput {
    /// JSON used by the Python and WASM bindings: `{"runs": [{"version",
    /// "alat_bohr", "final_energy_ry", "final_enthalpy_ry", "job_done",
    /// "frames": [{"source", "line", "labels", "atomic_numbers",
    /// "positions", "cell", "energy_ry", "forces", "stress"}]}]}`.
    pub fn to_json(&self) -> serde_json::Value {
        let runs: Vec<_> = self
            .runs
            .iter()
            .map(|run| {
                serde_json::json!({
                    "version": run.version,
                    "alat_bohr": run.alat_bohr,
                    "final_energy_ry": run.final_energy_ry,
                    "final_enthalpy_ry": run.final_enthalpy_ry,
                    "job_done": run.job_done,
                    "frames": run.frames.iter().map(frame_json).collect::<Vec<_>>(),
                })
            })
            .collect();
        serde_json::json!({ "runs": runs })
    }
}
