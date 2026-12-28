use super::{CoverageBasis, Entry, Period, RegistrySnapshot};
use crate::Error;
use crate::check::{self, require};
use chematic_resolver::is_valid_cas;
use std::collections::HashSet;

pub(super) fn period(p: &Period) -> Result<(), Error> {
    require(
        p.until.as_ref().is_none_or(|end| end > &p.from),
        "empty or reversed effective interval",
    )
}

pub(super) fn snapshot(s: &RegistrySnapshot) -> Result<(), Error> {
    require(s.schema_version == 2, "unsupported registry schema")?;
    require(!s.id.trim().is_empty(), "missing snapshot id")?;
    period(&s.coverage)?;
    require(
        s.coverage_basis != CoverageBasis::EnactedProjection || s.coverage.until.is_some(),
        "enacted projection needs a finite source-backed bound",
    )?;
    require(!s.entries.is_empty(), "empty source list")?;
    check::source(
        &s.source,
        "invalid source hash",
        "missing HTTPS source/terms URLs",
        "missing source attribution",
    )?;
    let mut ids = HashSet::new();
    for entry in &s.entries {
        require(ids.insert(&entry.id), "duplicate source entry id")?;
        validate_entry(entry)?;
    }
    Ok(())
}

fn validate_entry(e: &Entry) -> Result<(), Error> {
    require(
        [&e.id, &e.legal_name, &e.designation, &e.source_locator]
            .iter()
            .all(|s| !s.trim().is_empty()),
        "missing legal entry fields",
    )?;
    require(
        e.names.iter().all(|s| !s.trim().is_empty()),
        "blank source name",
    )?;
    require(
        e.cas_numbers.iter().all(|c| is_valid_cas(c)),
        "invalid source CAS",
    )?;
    period(&e.effective)
}
