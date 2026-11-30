//! NWChem output geometry and energies (Open Babel's `nwo` format).
//!
//! Open Babel returns one structure from an NWChem log. Here a log becomes
//! an [`NwchemOutput`] with:
//!
//! * one frame per `Geometry "<name>" -> "<name>"` table, with the atom tag,
//!   the nuclear charge column and the optimization step (`Step N`) it
//!   belongs to;
//! * every `Total SCF energy`, `Total DFT energy`, `Total MP2 energy`,
//!   `Total SCS-MP2 energy` and `<method> total energy / hartree` line
//!   (Hartree), and on each frame the first SCF or DFT energy printed after
//!   it (later ones of the same step are line-search points at other
//!   geometries);
//! * every `<method> ENERGY GRADIENTS` table: positions (bohr converted to
//!   Å) and the energy gradient (Hartree/bohr), which is also the only
//!   per-step geometry of a BOMD run;
//! * the first `Charge :` (SCF: `charge =`) and `Spin multiplicity:` (SCF:
//!   2 × `open shells` + 1) lines, the version
//!   banner, `Optimization converged`, and whether `Total times` (printed
//!   at the end of a run) was reached.
//!
//! Elements come from the tag as NWChem reads it (its leading letters name
//! the element); `Bq` (ghost) and `X` (dummy) tags have no element. Coordinates are
//! Å (`a.u.` tables converted with NWChem's 1.889725989 bohr/Å). The format
//! has no bonds, and none are invented. There is no writer.

use chematic_core::Element;

#[path = "nwchem_output/parse.rs"]
mod parse;
#[cfg(test)]
#[path = "nwchem_output/tests.rs"]
mod tests;

pub use parse::{nwchem_tag_element, parse_nwchem_output, parse_nwchem_output_with_limits};

/// NWChem's printed bohr-per-Å factor.
pub const NWCHEM_ANGSTROM_BOHR: f64 = 1.889_725_989;

/// Size limits.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct NwchemOutputLimits {
    pub max_input_bytes: usize,
    pub max_atoms: usize,
    pub max_frames: usize,
}

impl Default for NwchemOutputLimits {
    fn default() -> Self {
        Self {
            max_input_bytes: 1 << 30,
            max_atoms: 1_000_000,
            max_frames: 1_000_000,
        }
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct NwchemOutputFrame {
    /// 1-based line of the `Geometry "…" -> "…"` header.
    pub line: usize,
    /// Geometry name (`geometry`).
    pub name: String,
    /// Last `Step N` printed before the table, if any.
    pub step: Option<usize>,
    /// Tags as printed.
    pub labels: Vec<String>,
    /// `None` for `Bq` ghost atoms.
    pub elements: Vec<Option<Element>>,
    /// Nuclear charge column.
    pub nuclear_charges: Vec<f64>,
    /// Å.
    pub positions: Vec<[f64; 3]>,
    /// First SCF or DFT energy printed after this table, Hartree.
    pub energy: Option<f64>,
}

/// One `<method> ENERGY GRADIENTS` table (`DFT`, `RHF`, `UHF`, …), printed
/// for every gradient evaluation, including each BOMD step.
#[derive(Debug, Clone, PartialEq)]
pub struct NwchemGradient {
    /// 1-based line of the title.
    pub line: usize,
    pub method: String,
    pub labels: Vec<String>,
    /// Å (printed in bohr).
    pub positions: Vec<[f64; 3]>,
    /// Hartree/bohr, as printed.
    pub gradient: Vec<[f64; 3]>,
}

/// One total-energy line.
#[derive(Debug, Clone, PartialEq)]
pub struct NwchemOutputEnergy {
    /// `SCF`, `DFT`, `MP2`, `SCS-MP2`, `CCSD`, `CCSD(T)`, …
    pub method: String,
    pub hartree: f64,
    pub line: usize,
}

#[derive(Debug, Clone, PartialEq)]
pub struct NwchemOutput {
    /// Banner version (`7.0.0`).
    pub version: Option<String>,
    pub charge: Option<i32>,
    pub multiplicity: Option<u32>,
    pub frames: Vec<NwchemOutputFrame>,
    pub energies: Vec<NwchemOutputEnergy>,
    pub gradients: Vec<NwchemGradient>,
    /// `Optimization converged` was printed.
    pub optimization_converged: bool,
    /// `Total times` was printed.
    pub finished: bool,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NwchemOutputError {
    pub line: usize,
    pub message: String,
}

impl std::fmt::Display for NwchemOutputError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        if self.line == 0 {
            write!(f, "NWChem output: {}", self.message)
        } else {
            write!(f, "NWChem output line {}: {}", self.line, self.message)
        }
    }
}

impl std::error::Error for NwchemOutputError {}

pub(crate) fn error(line: usize, message: impl Into<String>) -> NwchemOutputError {
    NwchemOutputError {
        line,
        message: message.into(),
    }
}

impl NwchemOutput {
    /// JSON used by the Python and WASM bindings: `version`, `charge`,
    /// `multiplicity`, `optimization_converged`, `finished`, `energies`
    /// ([{"method", "hartree", "line"}]) and `frames` ([{"line", "name",
    /// "step", "labels", "atomic_numbers" (0 for ghosts),
    /// "nuclear_charges", "positions", "energy"}]) and `gradients`
    /// ([{"line", "method", "labels", "positions", "gradient"}]).
    pub fn to_json(&self) -> serde_json::Value {
        let frames: Vec<_> = self
            .frames
            .iter()
            .map(|f| {
                let numbers: Vec<u8> = f
                    .elements
                    .iter()
                    .map(|e| e.map_or(0, |e| e.atomic_number()))
                    .collect();
                serde_json::json!({
                    "line": f.line,
                    "name": f.name,
                    "step": f.step,
                    "labels": f.labels,
                    "atomic_numbers": numbers,
                    "nuclear_charges": f.nuclear_charges,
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
        let gradients: Vec<_> = self
            .gradients
            .iter()
            .map(|g| {
                serde_json::json!({
                    "line": g.line,
                    "method": g.method,
                    "labels": g.labels,
                    "positions": g.positions,
                    "gradient": g.gradient,
                })
            })
            .collect();
        serde_json::json!({
            "version": self.version,
            "charge": self.charge,
            "multiplicity": self.multiplicity,
            "optimization_converged": self.optimization_converged,
            "finished": self.finished,
            "energies": energies,
            "frames": frames,
            "gradients": gradients,
        })
    }
}
