use wasm_bindgen::prelude::*;

/// Read a bounded Cartesian PQS input as JSON.
#[wasm_bindgen]
pub fn parse_pqs_json(text: &str) -> Result<String, JsValue> {
    crate::bounded_record::read_json("PQS", text, chematic_mol::parse_pqs, |r| r.atoms.len())
}
/// Write a bounded Cartesian PQS input from JSON.
#[wasm_bindgen]
pub fn write_pqs_json(text: &str) -> Result<String, JsValue> {
    crate::bounded_record::write_json(
        "PQS",
        text,
        |r: &chematic_mol::PqsInput| chematic_mol::write_pqs(r),
        |r| r.atoms.len(),
    )
}
