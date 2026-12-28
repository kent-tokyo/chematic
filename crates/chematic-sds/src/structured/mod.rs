//! Schema version 2: the version 1 document plus structured `details` for
//! sections 1, 2, 3, 14 and 15. Version 1 input is read unchanged.
mod checks;
mod diff;
mod model;

pub use diff::compare_structured;
pub use model::*;

use crate::{Document, Error, Review, ValidationReport};
use serde::de::{Deserializer, MapAccess, Visitor};
use serde_json::value::RawValue;
use std::{collections::BTreeMap, fmt};

/// A [`Document`] with its structured details.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub struct StructuredDocument {
    pub document: Document,
    pub details: Details,
}

/// Top-level members kept as source text, so that concentration precision is
/// still checked by [`Document`]. Duplicate keys are rejected.
struct Members(BTreeMap<String, Box<RawValue>>);

impl<'de> serde::Deserialize<'de> for Members {
    fn deserialize<D: Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
        struct Read;
        impl<'de> Visitor<'de> for Read {
            type Value = Members;
            fn expecting(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
                f.write_str("an SDS document object")
            }
            fn visit_map<A: MapAccess<'de>>(self, mut map: A) -> Result<Members, A::Error> {
                let mut members = BTreeMap::new();
                while let Some((key, value)) = map.next_entry::<String, Box<RawValue>>()? {
                    if members.insert(key.clone(), value).is_some() {
                        return Err(serde::de::Error::custom(format!("duplicate field {key}")));
                    }
                }
                Ok(Members(members))
            }
        }
        d.deserialize_map(Read)
    }
}

fn fail(e: impl fmt::Display) -> Error {
    Error(e.to_string())
}

fn raw(text: &str) -> Result<Box<RawValue>, Error> {
    RawValue::from_string(text.into()).map_err(fail)
}

impl StructuredDocument {
    pub fn new(document: Document, details: Details) -> Self {
        Self { document, details }
    }

    /// Read schema version 1 or 2. `details` requires version 2.
    pub fn from_json(json: &str) -> Result<Self, Error> {
        let Members(mut members) = serde_json::from_str(json).map_err(fail)?;
        let details = members.remove("details");
        let version = members.get("schema_version").map(|v| v.get().to_string());
        if version.as_deref() == Some("2") {
            members.insert("schema_version".into(), raw("1")?);
        } else if details.is_some() {
            return Err(Error("SDS details require schema_version 2".into()));
        }
        let base = serde_json::to_string(&members).map_err(fail)?;
        let details = match details {
            Some(text) => serde_json::from_str(text.get()).map_err(fail)?,
            None => Details::default(),
        };
        Ok(Self::new(Document::from_json(&base)?, details))
    }

    /// Version 1 JSON when there are no details, otherwise version 2.
    pub fn to_json(&self) -> Result<String, Error> {
        if self.details.is_empty() {
            return self.document.to_json();
        }
        let Members(mut members) = serde_json::from_str(&self.document.to_json()?).map_err(fail)?;
        if self.document.schema_version == 1 {
            members.insert("schema_version".into(), raw("2")?);
        }
        let details = serde_json::to_string(&self.details).map_err(fail)?;
        members.insert("details".into(), raw(&details)?);
        serde_json::to_string_pretty(&members).map_err(fail)
    }

    /// Version 1 checks followed by the checks across sections.
    pub fn validate(&self) -> ValidationReport {
        let mut report = self.document.validate();
        checks::details(&self.document, &self.details, &mut report);
        report
    }

    pub fn review(&self) -> Review {
        let unclassified = !self.details.unclassified_values.is_empty();
        crate::review::build(&self.document, self.validate(), unclassified)
    }
}
