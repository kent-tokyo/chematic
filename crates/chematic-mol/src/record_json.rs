//! Strict JSON decoding shared by the text-preserving record formats.

use crate::cjson_record::UniqueValue;
use serde::de::DeserializeOwned;

/// Deserialize an editable record: byte limit, then recursively unique keys,
/// then the typed shape. The caller still validates the record.
pub(crate) fn parse<T: DeserializeOwned, E>(
    text: &str,
    max_input_bytes: usize,
    error: impl Fn(usize, String) -> E,
) -> Result<T, E> {
    if text.len() > max_input_bytes {
        return Err(error(0, "JSON byte limit exceeded".to_string()));
    }
    let value: UniqueValue = serde_json::from_str(text).map_err(|e| error(0, e.to_string()))?;
    serde_json::from_value(value.0).map_err(|e| error(0, e.to_string()))
}
