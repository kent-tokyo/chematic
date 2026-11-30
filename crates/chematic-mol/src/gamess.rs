//! GAMESS (US) and Firefly output geometry (Open Babel's `gamout` format).
//!
//! Open Babel returns one structure from a GAMESS log. Here a log becomes a
//! [`GamessOutput`] with:
//!
//! * the input geometry (`ATOM ATOMIC COORDINATES (BOHR)`), with element
//!   from the nuclear charge column and the atom label as printed;
//! * one step per `COORDINATES OF ALL ATOMS ARE (ANGS)` block of a geometry
//!   search, and the blocks printed after `EQUILIBRIUM GEOMETRY LOCATED`
//!   marked as such;
//! * every `FINAL … ENERGY IS` value (Hartree) with its method label, and
//!   on each frame the last one printed for it;
//! * `CHARGE OF MOLECULE` and the `SPIN MULTIPLICITY` (Firefly: `STATE
//!   MULTIPLICITY`) line after it, the program and version
//!   banner, and whether the run terminated normally.
//!
//! Coordinates are Å (bohr converted with GAMESS's 0.52917724924 Å). The
//! format has no bonds, and none are invented. There is no writer.

use chematic_core::Element;

#[path = "gamess/parse.rs"]
mod parse;
#[cfg(test)]
#[path = "gamess/tests.rs"]
mod tests;

pub use parse::{parse_gamess_output, parse_gamess_output_with_limits};

/// GAMESS's `BOHR` constant (Å).
pub const GAMESS_BOHR_ANGSTROM: f64 = 0.529_177_249_24;

/// Size limits.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct GamessLimits {
    pub max_input_bytes: usize,
    pub max_atoms: usize,
    pub max_frames: usize,
}

impl Default for GamessLimits {
    fn default() -> Self {
        Self {
            max_input_bytes: 1 << 30,
            max_atoms: 1_000_000,
            max_frames: 1_000_000,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GamessFrameSource {
    /// `ATOM ATOMIC COORDINATES (BOHR)` input table.
    Input,
    /// A geometry-search point.
    Step,
    /// Printed after `EQUILIBRIUM GEOMETRY LOCATED`.
    Equilibrium,
}

#[derive(Debug, Clone, PartialEq)]
pub struct GamessFrame {
    pub source: GamessFrameSource,
    /// 1-based line of the table header.
    pub line: usize,
    /// Å.
    pub positions: Vec<[f64; 3]>,
    /// Last `FINAL … ENERGY IS` printed for this frame, Hartree.
    pub energy: Option<f64>,
}

/// One `FINAL R-B3LYP ENERGY IS -382.05 AFTER 10 ITERATIONS` line.
#[derive(Debug, Clone, PartialEq)]
pub struct GamessEnergy {
    /// Text between `FINAL` and `ENERGY IS` (`R-B3LYP`, `RHF`, empty).
    pub method: String,
    pub hartree: f64,
    pub line: usize,
}

#[derive(Debug, Clone, PartialEq)]
pub struct GamessOutput {
    /// `GAMESS` or `Firefly`.
    pub program: String,
    /// Banner text after `VERSION =` / `version`.
    pub version: Option<String>,
    /// Atom labels of the input table.
    pub labels: Vec<String>,
    pub elements: Vec<Element>,
    pub charge: Option<i32>,
    pub multiplicity: Option<u32>,
    pub frames: Vec<GamessFrame>,
    pub energies: Vec<GamessEnergy>,
    /// `TERMINATED NORMALLY` was printed.
    pub terminated_normally: bool,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct GamessError {
    pub line: usize,
    pub message: String,
}

impl std::fmt::Display for GamessError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        if self.line == 0 {
            write!(f, "GAMESS output: {}", self.message)
        } else {
            write!(f, "GAMESS output line {}: {}", self.line, self.message)
        }
    }
}

impl std::error::Error for GamessError {}

pub(crate) fn error(line: usize, message: impl Into<String>) -> GamessError {
    GamessError {
        line,
        message: message.into(),
    }
}

impl GamessOutput {
    /// JSON used by the Python and WASM bindings: `program`, `version`,
    /// `labels`, `atomic_numbers`, `charge`, `multiplicity`,
    /// `terminated_normally`, `energies` ([{"method", "hartree", "line"}])
    /// and `frames` ([{"source", "line", "positions", "energy"}]).
    pub fn to_json(&self) -> serde_json::Value {
        let frames: Vec<_> = self
            .frames
            .iter()
            .map(|f| {
                serde_json::json!({
                    "source": match f.source {
                        GamessFrameSource::Input => "input",
                        GamessFrameSource::Step => "step",
                        GamessFrameSource::Equilibrium => "equilibrium",
                    },
                    "line": f.line,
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
            "program": self.program,
            "version": self.version,
            "labels": self.labels,
            "atomic_numbers": self.elements.iter().map(|e| e.atomic_number()).collect::<Vec<_>>(),
            "charge": self.charge,
            "multiplicity": self.multiplicity,
            "terminated_normally": self.terminated_normally,
            "energies": energies,
            "frames": frames,
        })
    }
}
