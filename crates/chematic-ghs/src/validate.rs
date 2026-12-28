use crate::{Classification, Dataset, Error, Record};
use chematic_resolver::is_valid_cas;
use std::collections::HashSet;

pub(crate) fn dataset(d: &Dataset) -> Result<(), Error> {
    if d.schema_version != 1
        || d.id.is_empty()
        || d.edition.is_empty()
        || d.jurisdiction.is_empty()
        || d.records.is_empty()
        || d.available_from >= d.available_until
    {
        return Err(Error("invalid GHS dataset metadata".into()));
    }
    let s = &d.source;
    if d.available_from > s.retrieved_on {
        return Err(Error("GHS edition starts after source retrieval".into()));
    }
    if s.sha256.len() != 64
        || !s.sha256.bytes().all(|b| b.is_ascii_hexdigit())
        || [&s.url, &s.download_url, &s.terms_url]
            .iter()
            .any(|s| !s.starts_with("https://"))
        || [&s.publisher, &s.title, &s.attribution, &s.transformation]
            .iter()
            .any(|s| s.trim().is_empty())
    {
        return Err(Error("invalid GHS source provenance".into()));
    }
    let mut ids = HashSet::new();
    for r in &d.records {
        if !ids.insert(&r.id) {
            return Err(Error("duplicate GHS record id".into()));
        }
        record(r)?;
    }
    Ok(())
}

pub(crate) fn record(r: &Record) -> Result<(), Error> {
    if r.id.trim().is_empty()
        || r.names.is_empty()
        || r.names.iter().any(|s| s.trim().is_empty())
        || !r.cas_numbers.iter().all(|s| is_valid_cas(s))
        || r.classifications.is_empty()
    {
        return Err(Error("invalid or duplicate GHS source record".into()));
    }
    let mut endpoints = HashSet::new();
    for c in &r.classifications {
        if c.endpoint.is_empty()
            || !endpoints.insert(&c.endpoint)
            || c.source_locator.is_empty()
            || !normalization_matches(c)
        {
            return Err(Error(format!(
                "GHS normalization/source endpoint mismatch: {} / {}",
                r.id, c.endpoint
            )));
        }
        classification(c)?;
    }
    Ok(())
}

/// Japanese source wording is checked by [`crate::normalize`]. Other languages,
/// which it leaves unrecognized, may also match the canonical reading.
fn normalization_matches(c: &Classification) -> bool {
    let (state, categories) = crate::normalize(&c.raw);
    if (c.state, &c.categories) == (state, &categories) {
        return true;
    }
    if state != crate::ClassificationState::Unrecognized {
        return false;
    }
    let read = crate::canonical(&c.raw);
    let found: HashSet<&str> = read.categories.iter().map(|c| c.token.as_str()).collect();
    read.state == c.state
        && c.categories
            .iter()
            .map(String::as_str)
            .collect::<HashSet<_>>()
            == found
}

fn classification(c: &Classification) -> Result<(), Error> {
    if !c.label_elements_reported
        && (!c.hazard_statements.is_empty()
            || !c.precautionary_statements.is_empty()
            || !c.pictograms.is_empty()
            || !c.signal_words.is_empty())
    {
        return Err(Error(
            "label evidence present but source label columns marked absent".into(),
        ));
    }
    if c.pictograms.iter().any(|p| {
        !matches!(
            p.as_str(),
            "GHS01" | "GHS02" | "GHS03" | "GHS04" | "GHS05" | "GHS06" | "GHS07" | "GHS08" | "GHS09"
        )
    }) {
        return Err(Error("unknown published GHS pictogram code".into()));
    }
    if c.signal_words
        .iter()
        .any(|s| !matches!(s.as_str(), "危険" | "警告" | "Danger" | "Warning"))
    {
        return Err(Error("unknown published signal word".into()));
    }
    for statement in &c.hazard_statements {
        validate_code(&statement.code, 'H')?;
    }
    for statement in &c.precautionary_statements {
        validate_code(&statement.code, 'P')?;
    }
    Ok(())
}

fn validate_code(code: &str, kind: char) -> Result<(), Error> {
    for part in code.split('+') {
        if !part.is_ascii() {
            return Err(Error(format!("invalid published {kind} code: {code}")));
        }
        let prefix = if part.starts_with("EUH") && kind == 'H' {
            3
        } else {
            1
        };
        let tail = &part[prefix.min(part.len())..];
        if !(part.starts_with(kind) || (kind == 'H' && part.starts_with("EUH")))
            || tail.len() < 3
            || !tail.as_bytes()[..3].iter().all(u8::is_ascii_digit)
            || !tail[3..].bytes().all(|b| b.is_ascii_alphabetic())
        {
            return Err(Error(format!("invalid published {kind} code: {code}")));
        }
    }
    Ok(())
}
