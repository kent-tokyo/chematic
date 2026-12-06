use wasm_bindgen::prelude::*;

/// Read a bounded PCModel record as JSON.
#[wasm_bindgen]
pub fn parse_pcmodel_json(text: &str) -> Result<String, JsValue> {
    crate::bounded_record::read_json("PCModel", text, chematic_mol::parse_pcmodel, |r| {
        r.atoms.len()
    })
}
/// Write a bounded PCModel record from JSON.
#[wasm_bindgen]
pub fn write_pcmodel_json(text: &str) -> Result<String, JsValue> {
    crate::bounded_record::write_json(
        "PCModel",
        text,
        |r: &chematic_mol::PcmodelRecord| chematic_mol::write_pcmodel(r),
        |r| r.atoms.len(),
    )
}
