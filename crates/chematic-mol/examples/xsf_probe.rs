//! Read XSF/AXSF files and print every frame's numbers, plus whether a
//! write-then-read gives the same record (`scripts/validation/xsf_files.py`).
//!
//! Usage: `xsf_probe FILE...`; one JSON object per file on stdout.

use chematic_mol::{parse_xsf, write_xsf};

fn main() {
    for path in std::env::args().skip(1) {
        let text = std::fs::read_to_string(&path).expect("readable file");
        let value = match parse_xsf(&text) {
            Err(error) => serde_json::json!({ "path": path, "error": error.to_string() }),
            Ok(record) => {
                let stable = write_xsf(&record)
                    .ok()
                    .and_then(|t| parse_xsf(&t).ok())
                    .is_some_and(|back| back == record);
                let frames: Vec<_> = (0..record.frames.len())
                    .map(|i| match record.frame_geometry(i) {
                        Ok(g) => serde_json::json!({
                            "numbers": g.elements.iter().map(|e| e.atomic_number()).collect::<Vec<_>>(),
                            "positions": g.positions,
                            "cell": g.cell,
                            "forces": g.forces,
                        }),
                        Err(e) => serde_json::json!({ "error": e.to_string() }),
                    })
                    .collect();
                serde_json::json!({ "path": path, "stable": stable, "frames": frames, "blocks": record.blocks.len() })
            }
        };
        println!("{value}");
    }
}
