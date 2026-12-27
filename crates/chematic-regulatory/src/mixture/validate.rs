use super::*;
use crate::{Error, Source, registry::Period};
use chematic_resolver::is_valid_cas;
use std::collections::{BTreeMap, HashSet};
fn require(ok: bool, message: &str) -> Result<(), Error> {
    if ok {
        Ok(())
    } else {
        Err(Error(message.into()))
    }
}
fn period(p: &Period) -> bool {
    p.until.as_ref().is_none_or(|end| &p.from < end)
}
fn sources(s: &BTreeMap<String, Source>) -> Result<(), Error> {
    require(!s.is_empty(), "missing mixture/rule source metadata")?;
    for (id, v) in s {
        require(
            !id.trim().is_empty()
                && [&v.publisher, &v.title, &v.attribution, &v.transformation]
                    .iter()
                    .all(|v| !v.trim().is_empty())
                && [&v.url, &v.download_url, &v.terms_url]
                    .iter()
                    .all(|v| !v.trim().is_empty())
                && v.sha256.len() == 64
                && v.sha256.bytes().all(|b| b.is_ascii_hexdigit()),
            "invalid mixture source provenance",
        )?;
    }
    Ok(())
}
fn refs(rs: &[Evidence], s: &BTreeMap<String, Source>) -> Result<(), Error> {
    require(
        !rs.is_empty()
            && rs
                .iter()
                .all(|r| s.contains_key(&r.source_id) && !r.locator.trim().is_empty()),
        "missing/broken mixture evidence reference",
    )
}
fn unique_nonempty<'a>(values: impl Iterator<Item = &'a str>) -> bool {
    let mut ids = HashSet::new();
    values
        .into_iter()
        .all(|s| !s.trim().is_empty() && ids.insert(s))
}
pub(super) fn rules(rs: &RuleSet) -> Result<(), Error> {
    require(
        rs.schema_version == 1
            && !rs.id.trim().is_empty()
            && period(&rs.coverage)
            && !rs.rules.is_empty(),
        "invalid mixture rule set",
    )?;
    sources(&rs.sources)?;
    require(
        rs.sources
            .values()
            .all(|s| rs.verified_through <= s.retrieved_on),
        "rule currency extends beyond source verification",
    )?;
    require(
        unique_nonempty(rs.rules.iter().map(|r| r.id.as_str())),
        "empty/duplicate mixture rule id",
    )?;
    for r in &rs.rules {
        rule(r, &rs.sources)?;
    }
    Ok(())
}
fn rule(r: &Rule, s: &BTreeMap<String, Source>) -> Result<(), Error> {
    require(
        !r.title.trim().is_empty()
            && period(&r.effective)
            && !r.forms.is_empty()
            && !r.forms.contains(&Form::Unknown),
        "invalid mixture rule scope/period",
    )?;
    require(
        r.conversion_basis
            .as_ref()
            .is_none_or(|v| !v.trim().is_empty()),
        "empty conversion basis",
    )?;
    match &r.target {
        Target::Cas { cas } => require(is_valid_cas(cas), "invalid rule CAS")?,
        Target::Group { id } => require(!id.trim().is_empty(), "empty rule group")?,
    }
    require(
        unique_nonempty(
            r.required_facts
                .iter()
                .chain(&r.exemptions)
                .map(String::as_str),
        ),
        "duplicate/empty/conflicting condition key",
    )?;
    refs(&r.references, s)
}
pub(super) fn mixture(m: &Mixture) -> Result<(), Error> {
    require(
        !m.id.trim().is_empty() && !m.components.is_empty(),
        "mixture identity/components missing",
    )?;
    sources(&m.sources)?;
    require(
        unique_nonempty(m.components.iter().map(|c| c.id.as_str())),
        "duplicate/empty component id",
    )?;
    for c in &m.components {
        component(c, &m.sources)?;
    }
    for f in &m.facts {
        require(!f.key.trim().is_empty(), "empty condition key")?;
        refs(&f.references, &m.sources)?;
    }
    let basis = m.components[0].basis;
    if m.components
        .iter()
        .all(|c| c.basis == basis && c.concentration.is_some())
    {
        let low: u128 = m
            .components
            .iter()
            .map(|c| c.concentration.as_ref().unwrap().min.0 as u128)
            .sum();
        let high: u128 = m
            .components
            .iter()
            .map(|c| c.concentration.as_ref().unwrap().max.0 as u128)
            .sum();
        require(
            low <= percent::FULL as u128
                && (!m.composition_complete || high >= percent::FULL as u128),
            "infeasible mixture composition total",
        )?;
    }
    Ok(())
}
fn component(c: &Component, s: &BTreeMap<String, Source>) -> Result<(), Error> {
    require(
        !c.name.trim().is_empty() && c.cas.as_deref().is_none_or(is_valid_cas),
        "invalid component identity",
    )?;
    if let Some(i) = &c.concentration {
        require(i.min <= i.max, "reversed concentration interval")?;
    }
    refs(&c.references, s)?;
    for v in &c.memberships {
        require(!v.group_id.trim().is_empty(), "empty membership group")?;
        refs(&v.references, s)?;
    }
    for v in &c.relationships {
        require(
            is_valid_cas(&v.parent_cas)
                && matches!(v.form, Form::Salt | Form::Hydrate | Form::Isomer),
            "invalid derivative relationship",
        )?;
        refs(&v.references, s)?;
    }
    require(
        unique_nonempty(c.conversions.iter().map(|v| v.basis.as_str())),
        "duplicate/empty conversion basis",
    )?;
    for v in &c.conversions {
        require(
            v.denominator > 0 && v.numerator <= v.denominator,
            "invalid contribution conversion factor",
        )?;
        refs(&v.references, s)?;
    }
    Ok(())
}
