//! Checks shared by the v1 catalog and the v2 registry.

use crate::{Error, Identifier, Source};
use chematic_resolver::{is_valid_cas, normalize_name};

pub(crate) fn require(ok: bool, message: &str) -> Result<(), Error> {
    if ok {
        Ok(())
    } else {
        Err(Error(message.into()))
    }
}

/// Provenance of a bundled or supplied list. The messages differ per schema.
pub(crate) fn source(
    src: &Source,
    hash_message: &str,
    url_message: &str,
    text_message: &str,
) -> Result<(), Error> {
    require(
        src.sha256.len() == 64 && src.sha256.bytes().all(|b| b.is_ascii_hexdigit()),
        hash_message,
    )?;
    require(
        [&src.url, &src.download_url, &src.terms_url]
            .iter()
            .all(|s| s.starts_with("https://")),
        url_message,
    )?;
    require(
        [
            &src.publisher,
            &src.title,
            &src.attribution,
            &src.transformation,
        ]
        .iter()
        .all(|s| !s.trim().is_empty()),
        text_message,
    )
}

/// The index key of a query: a checked CAS number, or a normalized name.
pub(crate) enum Key<'a> {
    Cas(&'a str),
    Name(String),
}

pub(crate) fn key<'a>(query: &'a Identifier, empty_name_message: &str) -> Result<Key<'a>, Error> {
    match query {
        Identifier::Cas(s) => {
            require(is_valid_cas(s), "invalid CAS registry number")?;
            Ok(Key::Cas(s))
        }
        Identifier::Name(s) => {
            let key = normalize_name(s);
            require(!key.is_empty(), empty_name_message)?;
            Ok(Key::Name(key))
        }
    }
}

/// Normalized index keys for one record's names, without duplicates.
pub(crate) fn name_keys<'a>(names: impl Iterator<Item = &'a String>) -> Vec<String> {
    let mut keys: Vec<_> = names.map(|s| normalize_name(s)).collect();
    keys.sort();
    keys.dedup();
    keys
}
