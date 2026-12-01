//! Print CSSR files as one JSON line per file, with the rewritten text
//! (used by scripts/validation/cssr_files.py).
fn main() {
    for path in std::env::args().skip(1) {
        let text = match std::fs::read(&path) {
            Ok(bytes) => String::from_utf8_lossy(&bytes).into_owned(),
            Err(e) => {
                println!("{}", serde_json::json!({ "error": e.to_string() }));
                continue;
            }
        };
        match chematic_mol::parse_cssr(&text) {
            Ok(record) => {
                let mut json = record.to_json();
                match chematic_mol::write_cssr(&record) {
                    Ok(written) => {
                        let again = chematic_mol::parse_cssr(&written).map(|r| r == record);
                        json["rewritten"] = serde_json::json!(written);
                        json["round_trip_equal"] = serde_json::json!(again.unwrap_or(false));
                    }
                    Err(e) => json["write_error"] = serde_json::json!(e.to_string()),
                }
                println!("{json}");
            }
            Err(e) => println!("{}", serde_json::json!({ "error": e.to_string() })),
        }
    }
}
