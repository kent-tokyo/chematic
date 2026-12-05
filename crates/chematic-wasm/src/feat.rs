use wasm_bindgen::prelude::*;

/// Read a bounded Feature record as JSON.
#[wasm_bindgen]
pub fn parse_feat_json(text: &str) -> Result<String, JsValue> {
    crate::bounded_record::read_json("Feature", text, chematic_mol::parse_feat, |r| r.atoms.len())
}
/// Write a bounded Feature record from JSON.
#[wasm_bindgen]
pub fn write_feat_json(text: &str) -> Result<String, JsValue> {
    crate::bounded_record::write_json(
        "Feature",
        text,
        |r: &chematic_mol::FeatRecord| chematic_mol::write_feat(r),
        |r| r.atoms.len(),
    )
}
