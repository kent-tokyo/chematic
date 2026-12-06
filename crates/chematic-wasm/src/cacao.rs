use wasm_bindgen::prelude::*;

/// Read a bounded Cacao Cartesian record as JSON.
#[wasm_bindgen]
pub fn parse_cacao_json(text: &str) -> Result<String, JsValue> {
    crate::bounded_record::read_json("Cacao", text, chematic_mol::parse_cacao, |r| r.atoms.len())
}
/// Write a bounded Cacao Cartesian record from JSON.
#[wasm_bindgen]
pub fn write_cacao_json(text: &str) -> Result<String, JsValue> {
    crate::bounded_record::write_json(
        "Cacao",
        text,
        |r: &chematic_mol::CacaoRecord| chematic_mol::write_cacao(r),
        |r| r.atoms.len(),
    )
}
