//! Read SHELX .ins/.res files and print the decoded asymmetric unit
//! (`scripts/validation/shelx_files.py`).
//!
//! Usage: `shelx_probe FILE...`; one JSON object per file on stdout.

use chematic_mol::{parse_shelx, write_shelx};

fn main() {
    for path in std::env::args().skip(1) {
        let text = std::fs::read_to_string(&path).expect("readable file");
        let value = match parse_shelx(&text)
            .map_err(|e| e.to_string())
            .and_then(|doc| {
                let geometry = doc.geometry().map_err(|e| e.to_string())?;
                Ok((write_shelx(&doc) == text.replace("\r\n", "\n"), geometry))
            }) {
            Err(error) => serde_json::json!({ "path": path, "error": error }),
            Ok((identical, g)) => serde_json::json!({
                "path": path,
                "identical": identical,
                "numbers": g.elements.iter().map(|e| e.atomic_number()).collect::<Vec<_>>(),
                "positions": g.positions,
                "occupancies": g.occupancies,
                "lattice": g.lattice,
            }),
        };
        println!("{value}");
    }
}
