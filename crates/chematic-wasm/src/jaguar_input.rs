use wasm_bindgen::prelude::*;

/// Read a bounded Cartesian Jaguar input as JSON.
#[wasm_bindgen]
pub fn parse_jaguar_input_json(text: &str) -> Result<String, JsValue> {
    crate::bounded_record::read_json("Jaguar", text, chematic_mol::parse_jaguar_input, |r| {
        r.atoms.len()
    })
}
/// Write a bounded Cartesian Jaguar input from JSON.
#[wasm_bindgen]
pub fn write_jaguar_input_json(text: &str) -> Result<String, JsValue> {
    crate::bounded_record::write_json(
        "Jaguar",
        text,
        |r: &chematic_mol::JaguarInput| chematic_mol::write_jaguar_input(r),
        |r| r.atoms.len(),
    )
}
