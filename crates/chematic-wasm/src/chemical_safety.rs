//! Opt-in offline regulatory/GHS JSON bindings. The embedded sources do not
//! enter the default WASM build; enable the named Cargo feature explicitly.
use wasm_bindgen::prelude::*;

fn error(e: impl std::fmt::Display) -> JsValue {
    JsValue::from_str(&e.to_string())
}

#[cfg(feature = "regulatory")]
fn query(value: &str) -> Result<chematic_regulatory::Identifier, JsValue> {
    if value.len() > 4096 {
        return Err(error("query exceeds 4096 bytes"));
    }
    serde_json::from_str(value).map_err(error)
}

/// Original JP 化管法 source screen, with explicit date and jurisdiction.
#[cfg(feature = "regulatory")]
#[wasm_bindgen]
pub fn regulatory_lookup_json(
    query_json: &str,
    jurisdiction: &str,
    as_of: &str,
) -> Result<String, JsValue> {
    let q = query(query_json)?;
    let date = as_of.parse().map_err(error)?;
    let r = chematic_regulatory::Catalog::japan()
        .map_err(error)?
        .lookup(&q, jurisdiction, &date)
        .map_err(error)?;
    serde_json::to_string(&r).map_err(error)
}

/// Dated multi-law source screen. Optional JSON is an explicit local snapshot
/// array; no network requests or jurisdiction/identity guesses occur.
#[cfg(feature = "regulatory")]
#[wasm_bindgen]
pub fn regulatory_screen_json(
    query_json: &str,
    law: &str,
    as_of: &str,
    snapshots_json: Option<String>,
) -> Result<String, JsValue> {
    use chematic_regulatory::registry::{Law, Registry};
    let q = query(query_json)?;
    let law: Law = serde_json::from_value(serde_json::json!(law)).map_err(error)?;
    let date = as_of.parse().map_err(error)?;
    let local;
    let registry = if let Some(s) = snapshots_json {
        local = Registry::from_json(&s).map_err(error)?;
        &local
    } else {
        Registry::japan().map_err(error)?
    };
    serde_json::to_string(&registry.lookup(&q, law, &date).map_err(error)?).map_err(error)
}

/// Published GHS evidence from an explicit local JSON dataset array. No
/// third-party GHS database is redistributed or silently acquired.
#[cfg(feature = "ghs")]
#[wasm_bindgen]
pub fn ghs_lookup_json(
    query_json: &str,
    jurisdiction: &str,
    as_of: &str,
    datasets_json: Option<String>,
) -> Result<String, JsValue> {
    if query_json.len() > 4096 {
        return Err(error("query exceeds 4096 bytes"));
    }
    let q: chematic_ghs::Identifier = serde_json::from_str(query_json).map_err(error)?;
    let date = as_of.parse().map_err(error)?;
    let s =
        datasets_json.ok_or_else(|| error("supply an explicit locally acquired GHS dataset"))?;
    let catalog = chematic_ghs::Catalog::from_json(&s).map_err(error)?;
    serde_json::to_string(&catalog.lookup(&q, jurisdiction, &date).map_err(error)?).map_err(error)
}

/// Reusable local GHS catalog for browser/Node batch processing. Constructor
/// data come from the caller; no third-party database or network is embedded.
#[cfg(feature = "ghs")]
#[wasm_bindgen(js_name = GhsCatalog)]
pub struct WasmGhsCatalog {
    inner: chematic_ghs::Catalog,
}

#[cfg(feature = "ghs")]
#[wasm_bindgen(js_class = GhsCatalog)]
impl WasmGhsCatalog {
    #[wasm_bindgen(constructor)]
    pub fn new(datasets_json: &str) -> Result<WasmGhsCatalog, JsValue> {
        Ok(Self {
            inner: chematic_ghs::Catalog::from_json(datasets_json).map_err(error)?,
        })
    }

    pub fn lookup(
        &self,
        query_json: &str,
        jurisdiction: &str,
        as_of: &str,
    ) -> Result<String, JsValue> {
        if query_json.len() > 4096 {
            return Err(error("query exceeds 4096 bytes"));
        }
        let q = serde_json::from_str(query_json).map_err(error)?;
        let day = as_of.parse().map_err(error)?;
        serde_json::to_string(&self.inner.lookup(&q, jurisdiction, &day).map_err(error)?)
            .map_err(error)
    }
}

/// Consistency report for caller-provided structured SDS JSON; not legal approval.
#[cfg(feature = "sds")]
#[wasm_bindgen]
pub fn sds_validate_json(document_json: &str) -> Result<String, JsValue> {
    chematic_sds::validate_json(document_json).map_err(error)
}

/// Differences between an earlier and a later structured SDS document.
#[cfg(feature = "sds")]
#[wasm_bindgen]
pub fn sds_compare_json(old_json: &str, new_json: &str) -> Result<String, JsValue> {
    chematic_sds::compare_json(old_json, new_json).map_err(error)
}

/// Identity check and Japanese list screening of one structured SDS.
#[cfg(feature = "sds")]
#[wasm_bindgen]
pub fn sds_screen_json(document_json: &str, as_of: &str) -> Result<String, JsValue> {
    chematic_sds::screen_json(document_json, as_of).map_err(error)
}

/// Documents affected between two registry snapshot arrays.
#[cfg(feature = "sds")]
#[wasm_bindgen]
pub fn sds_assess_changes_json(
    documents_json: &str,
    previous_json: &str,
    current_json: &str,
) -> Result<String, JsValue> {
    chematic_sds::assess_changes_json(documents_json, previous_json, current_json).map_err(error)
}

/// Read MHLW SDS exchange-format JSON into `document`, `text_only` and
/// `assumed`.
#[cfg(feature = "sds")]
#[wasm_bindgen]
pub fn sds_from_mhlw_json(mhlw_json: &str, source_json: Option<String>) -> Result<String, JsValue> {
    chematic_sds::from_mhlw_json(mhlw_json, source_json.as_deref()).map_err(error)
}

/// Write a structured SDS as `mhlw` JSON with `not_written`.
#[cfg(feature = "sds")]
#[wasm_bindgen]
pub fn sds_to_mhlw_json(document_json: &str) -> Result<String, JsValue> {
    chematic_sds::to_mhlw_json(document_json).map_err(error)
}

/// Roundtrip a schema-checked SDS draft without generating missing information.
#[cfg(feature = "sds")]
#[wasm_bindgen]
pub fn sds_roundtrip_json(document_json: &str) -> Result<String, JsValue> {
    chematic_sds::StructuredDocument::from_json(document_json)
        .and_then(|d| d.to_json())
        .map_err(error)
}

/// Evaluate explicit mixture facts and rules; default rules cover JP PRTR/SDS
/// products only. Missing groups, exclusions or factors are never guessed.
#[cfg(feature = "regulatory")]
#[wasm_bindgen]
pub fn mixture_evaluate_json(
    mixture_json: &str,
    as_of: &str,
    rules_json: Option<String>,
) -> Result<String, JsValue> {
    use chematic_regulatory::mixture::{Mixture, RuleSet};
    let m = Mixture::from_json(mixture_json).map_err(error)?;
    let rules = if let Some(s) = rules_json {
        RuleSet::from_json(&s)
    } else {
        RuleSet::japan_prtr()
    }
    .map_err(error)?;
    serde_json::to_string(
        &rules
            .evaluate(&m, &as_of.parse().map_err(error)?)
            .map_err(error)?,
    )
    .map_err(error)
}

/// Exact source identifier lookup in an explicit local registry. No source
/// database is embedded for international regimes and no network is used.
#[cfg(feature = "regulatory")]
#[wasm_bindgen]
pub fn regulatory_code_lookup_json(
    namespace: &str,
    value: &str,
    law: &str,
    as_of: &str,
    snapshots_json: &str,
) -> Result<String, JsValue> {
    use chematic_regulatory::registry::{Law, Registry};
    let registry = Registry::from_json(snapshots_json).map_err(error)?;
    let law: Law = serde_json::from_value(serde_json::json!(law)).map_err(error)?;
    let r = registry
        .lookup_code(namespace, value, law, &as_of.parse().map_err(error)?)
        .map_err(error)?;
    serde_json::to_string(&r).map_err(error)
}

/// Reusable caller-local regulatory index for large master-data screens.
#[cfg(feature = "regulatory")]
#[wasm_bindgen(js_name = RegulatoryRegistry)]
pub struct WasmRegulatoryRegistry {
    inner: chematic_regulatory::registry::Registry,
}

#[cfg(feature = "regulatory")]
#[wasm_bindgen(js_class = RegulatoryRegistry)]
impl WasmRegulatoryRegistry {
    #[wasm_bindgen(constructor)]
    pub fn new(snapshots_json: &str) -> Result<WasmRegulatoryRegistry, JsValue> {
        Ok(Self {
            inner: chematic_regulatory::registry::Registry::from_json(snapshots_json)
                .map_err(error)?,
        })
    }

    pub fn screen(&self, query_json: &str, law: &str, as_of: &str) -> Result<String, JsValue> {
        let law = serde_json::from_value(serde_json::json!(law)).map_err(error)?;
        let r = self
            .inner
            .lookup(&query(query_json)?, law, &as_of.parse().map_err(error)?)
            .map_err(error)?;
        serde_json::to_string(&r).map_err(error)
    }

    pub fn screen_code(
        &self,
        namespace: &str,
        value: &str,
        law: &str,
        as_of: &str,
    ) -> Result<String, JsValue> {
        let law = serde_json::from_value(serde_json::json!(law)).map_err(error)?;
        let r = self
            .inner
            .lookup_code(namespace, value, law, &as_of.parse().map_err(error)?)
            .map_err(error)?;
        serde_json::to_string(&r).map_err(error)
    }
}
