use crate::{Error, Snapshot};
use chematic_resolver::is_valid_cas;
use std::collections::HashSet;

fn require(ok: bool, message: &str) -> Result<(), Error> {
    if ok {
        Ok(())
    } else {
        Err(Error(message.into()))
    }
}

pub(crate) fn validate(s: &Snapshot) -> Result<(), Error> {
    require(s.schema_version == 1, "unsupported snapshot schema")?;
    require(!s.id.trim().is_empty(), "empty snapshot id")?;
    require(
        s.jurisdiction == "JP" && s.law == "JP-PRTR-SDS",
        "unsupported law or jurisdiction",
    )?;
    require(!s.amendment.trim().is_empty(), "missing amendment")?;
    require(
        s.effective_from <= s.covered_through && s.covered_through <= s.source.retrieved_on,
        "invalid snapshot period",
    )?;
    validate_source(s)?;
    require(!s.substances.is_empty(), "empty snapshot")?;
    let mut ids = HashSet::new();
    for r in &s.substances {
        require(
            !r.chrip_id.is_empty() && ids.insert(&r.chrip_id),
            "empty or duplicate CHRIP id",
        )?;
        require(
            !r.name.trim().is_empty() && r.source_row >= 2,
            "missing substance name or source row",
        )?;
        require(
            r.cas.as_deref().is_none_or(is_valid_cas),
            "invalid source CAS number",
        )?;
        require(!r.designations.is_empty(), "missing designations")?;
        for d in &r.designations {
            require(
                !d.management_number.is_empty()
                    && d.management_number.bytes().all(|b| b.is_ascii_digit()),
                "invalid management number",
            )?;
            require(
                !d.legal_name.trim().is_empty() && !d.ordinance_number.trim().is_empty(),
                "missing legal designation",
            )?;
        }
    }
    Ok(())
}

fn validate_source(s: &Snapshot) -> Result<(), Error> {
    let src = &s.source;
    require(
        src.sha256.len() == 64 && src.sha256.bytes().all(|b| b.is_ascii_hexdigit()),
        "invalid source SHA-256",
    )?;
    require(
        [&src.url, &src.download_url, &src.terms_url]
            .iter()
            .all(|s| s.starts_with("https://")),
        "missing HTTPS source or terms URL",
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
        "missing source attribution or transformation",
    )
}
