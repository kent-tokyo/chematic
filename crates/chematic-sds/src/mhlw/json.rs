//! Small JSON helpers: strict parsing, taking mapped items out of the source
//! tree and listing what is left.
use super::MhlwItem;
use crate::Error;
use serde::de::{Deserialize, Deserializer, MapAccess, SeqAccess, Visitor};
use serde_json::{Map, Value, value::RawValue};
use std::{collections::BTreeMap, fmt};

pub(super) fn fail(e: impl fmt::Display) -> Error {
    Error(e.to_string())
}

/// A [`Value`] that rejects repeated member names, which would otherwise hide
/// all but one of the values.
struct Strict(Value);

impl<'de> Deserialize<'de> for Strict {
    fn deserialize<D: Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
        struct Read;
        impl<'de> Visitor<'de> for Read {
            type Value = Strict;
            fn expecting(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
                f.write_str("JSON")
            }
            fn visit_bool<E>(self, v: bool) -> Result<Strict, E> {
                Ok(Strict(v.into()))
            }
            fn visit_i64<E>(self, v: i64) -> Result<Strict, E> {
                Ok(Strict(v.into()))
            }
            fn visit_u64<E>(self, v: u64) -> Result<Strict, E> {
                Ok(Strict(v.into()))
            }
            fn visit_f64<E>(self, v: f64) -> Result<Strict, E> {
                Ok(Strict(v.into()))
            }
            fn visit_str<E>(self, v: &str) -> Result<Strict, E> {
                Ok(Strict(v.into()))
            }
            fn visit_unit<E>(self) -> Result<Strict, E> {
                Ok(Strict(Value::Null))
            }
            fn visit_seq<A: SeqAccess<'de>>(self, mut seq: A) -> Result<Strict, A::Error> {
                let mut out = Vec::new();
                while let Some(Strict(v)) = seq.next_element()? {
                    out.push(v);
                }
                Ok(Strict(out.into()))
            }
            fn visit_map<A: MapAccess<'de>>(self, mut map: A) -> Result<Strict, A::Error> {
                let mut out = Map::new();
                while let Some((key, Strict(v))) = map.next_entry::<String, Strict>()? {
                    if out.insert(key.clone(), v).is_some() {
                        return Err(serde::de::Error::custom(format!("duplicate field {key}")));
                    }
                }
                Ok(Strict(out.into()))
            }
        }
        d.deserialize_any(Read)
    }
}

/// The source tree and the untouched text of each top-level member.
pub(super) fn parse(text: &str) -> Result<(Value, BTreeMap<String, Box<RawValue>>), Error> {
    let Strict(tree) = serde_json::from_str(text).map_err(fail)?;
    if !tree.is_object() {
        return Err(Error("MHLW SDS data must be a JSON object".into()));
    }
    Ok((tree, serde_json::from_str(text).map_err(fail)?))
}

/// Remove the member at a `/`-separated path.
pub(super) fn take(v: &mut Value, path: &str) -> Option<Value> {
    let (parent, key) = match path.rsplit_once('/') {
        Some((parent, key)) => (v.pointer_mut(&format!("/{parent}"))?, key),
        None => (v, path),
    };
    parent.as_object_mut()?.remove(key)
}

/// Remove and return a non-blank string; other values stay in place.
pub(super) fn string(v: &mut Value, path: &str) -> Option<String> {
    let found = v.pointer(&format!("/{path}"))?.as_str()?;
    if found.trim().is_empty() {
        return None;
    }
    take(v, path)?.as_str().map(str::to_string)
}

/// Remove and return a list made only of strings.
pub(super) fn strings(v: &mut Value, path: &str) -> Vec<String> {
    let all_text = v
        .pointer(&format!("/{path}"))
        .and_then(Value::as_array)
        .is_some_and(|a| a.iter().all(Value::is_string));
    if !all_text {
        return Vec::new();
    }
    take(v, path)
        .and_then(|a| serde_json::from_value(a).ok())
        .unwrap_or_default()
}

/// Number of elements of the list at `path`.
pub(super) fn count(v: &Value, path: &str) -> usize {
    v.pointer(&format!("/{path}"))
        .and_then(Value::as_array)
        .map_or(0, Vec::len)
}

/// Every remaining scalar, by dotted path.
pub(super) fn leaves(v: &Value, path: &str, out: &mut Vec<MhlwItem>) {
    let join = |key: &str| match path {
        "" => key.to_string(),
        _ => format!("{path}.{key}"),
    };
    match v {
        Value::Object(o) => o.iter().for_each(|(k, v)| leaves(v, &join(k), out)),
        Value::Array(a) => a
            .iter()
            .enumerate()
            .for_each(|(i, v)| leaves(v, &join(&i.to_string()), out)),
        Value::Null => {}
        Value::String(s) if s.trim().is_empty() => {}
        Value::String(s) => out.push(MhlwItem {
            path: path.into(),
            value: s.clone(),
        }),
        other => out.push(MhlwItem {
            path: path.into(),
            value: other.to_string(),
        }),
    }
}
