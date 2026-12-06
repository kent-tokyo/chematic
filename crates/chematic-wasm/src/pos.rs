use wasm_bindgen::prelude::*;

/// Read a bounded POS crystal basis table with optional primitive vectors.
#[wasm_bindgen]
pub fn parse_pos_json(text: &str) -> Result<String, JsValue> {
    crate::bounded_record::read_json("POS", text, chematic_mol::parse_pos, |r| r.atoms.len())
}
