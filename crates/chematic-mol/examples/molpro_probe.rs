//! Print Molpro outputs as one JSON line per file
//! (used by scripts/validation/molpro_outputs.py).
fn main() {
    for path in std::env::args().skip(1) {
        let text = match std::fs::read(&path) {
            Ok(bytes) => String::from_utf8_lossy(&bytes).into_owned(),
            Err(e) => {
                println!("{}", serde_json::json!({ "error": e.to_string() }));
                continue;
            }
        };
        match chematic_mol::parse_molpro_output(&text) {
            Ok(out) => println!("{}", out.to_json()),
            Err(e) => println!("{}", serde_json::json!({ "error": e.to_string() })),
        }
    }
}
