use wasm_bindgen::prelude::*;

/// Read a bounded MacroModel record as JSON.
#[wasm_bindgen]
pub fn parse_macromodel_json(text: &str) -> Result<String, JsValue> {
    crate::bounded_record::read_json("MacroModel", text, chematic_mol::parse_macromodel, |r| {
        r.atoms.len()
    })
}
/// Write a bounded MacroModel record from JSON.
#[wasm_bindgen]
pub fn write_macromodel_json(text: &str) -> Result<String, JsValue> {
    crate::bounded_record::write_json(
        "MacroModel",
        text,
        |r: &chematic_mol::MacroModelRecord| chematic_mol::write_macromodel(r),
        |r| r.atoms.len(),
    )
}
