use wasm_bindgen::prelude::*;

/// Read a bounded CRK structure as JSON.
#[wasm_bindgen]
pub fn parse_crk_json(text: &str) -> Result<String, JsValue> {
    crate::bounded_record::read_json("CRK", text, chematic_mol::parse_crk, |r| r.atoms.len())
}
/// Write a bounded CRK structure from JSON.
#[wasm_bindgen]
pub fn write_crk_json(text: &str) -> Result<String, JsValue> {
    crate::bounded_record::write_json(
        "CRK",
        text,
        |r: &chematic_mol::CrkRecord| chematic_mol::write_crk(r),
        |r| r.atoms.len(),
    )
}
