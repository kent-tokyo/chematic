use wasm_bindgen::prelude::*;

/// Read a bounded Ball and Stick record as JSON.
#[wasm_bindgen]
pub fn parse_ball_stick_json(text: &str) -> Result<String, JsValue> {
    crate::bounded_record::read_json(
        "Ball and Stick",
        text,
        chematic_mol::parse_ball_stick,
        |r| r.atoms.len(),
    )
}
/// Write a bounded Ball and Stick record from JSON.
#[wasm_bindgen]
pub fn write_ball_stick_json(text: &str) -> Result<String, JsValue> {
    crate::bounded_record::write_json(
        "Ball and Stick",
        text,
        |r: &chematic_mol::BallStickRecord| chematic_mol::write_ball_stick(r),
        |r| r.atoms.len(),
    )
}
