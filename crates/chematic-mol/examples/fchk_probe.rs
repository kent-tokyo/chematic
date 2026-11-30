//! Read formatted checkpoints and print what chematic sees, for comparison
//! with cclib and Open Babel (`scripts/validation/fchk_real_files.py`).
//!
//! Usage: `fchk_probe FILE...`; one JSON object per file on stdout.

use chematic_mol::{parse_fchk, write_fchk};

fn main() {
    for path in std::env::args().skip(1) {
        let text = std::fs::read_to_string(&path).expect("readable file");
        let value = match parse_fchk(&text) {
            Err(error) => serde_json::json!({ "path": path, "error": error.to_string() }),
            Ok(record) => {
                let geometry = record.geometry().ok();
                serde_json::json!({
                    "path": path,
                    "sections": record.sections.len(),
                    "round_trip_identical": write_fchk(&record).ok().as_deref() == Some(text.as_str()),
                    "atomic_numbers": geometry.as_ref().map(|g| g.elements.iter().map(|e| e.atomic_number()).collect::<Vec<_>>()),
                    "positions": geometry.as_ref().map(|g| g.positions.clone()),
                    "charge": record.charge().ok().flatten(),
                    "multiplicity": record.multiplicity().ok().flatten(),
                    "total_energy": record.total_energy().ok().flatten(),
                    "mulliken": record.real_array("Mulliken Charges").ok().flatten(),
                })
            }
        };
        println!("{value}");
    }
}
