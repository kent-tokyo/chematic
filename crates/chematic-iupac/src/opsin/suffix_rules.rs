//! What each suffix does to the group it follows (`SuffixRules`).

use super::Error;
use super::suffix_table::{APPLICABILITY, RULES};

/// A rule's name and attributes.
pub(super) type Tag = (&'static str, &'static [(&'static str, &'static str)]);

/// Suffix value, required group subtype and index into the rules.
pub(super) type Applicable = (&'static str, Option<&'static str>, usize);

pub(super) fn tag_attr(tag: &Tag, name: &str) -> Option<&'static str> {
    tag.1.iter().find(|(k, _)| *k == name).map(|&(_, v)| v)
}

pub(super) fn has_specific_rules(group_type: &str) -> bool {
    APPLICABILITY.iter().any(|(t, _)| *t == group_type)
}

pub(super) fn suffix_rules(
    group_type: &str,
    suffix: &str,
    subtype: &str,
) -> Result<&'static [Tag], Error> {
    let Some((_, suffixes)) = APPLICABILITY.iter().find(|(t, _)| *t == group_type) else {
        return Err(Error::new(format!(
            "Suffix Type: {group_type} does not have a corresponding groupType entry"
        )));
    };
    let mut found = None;
    let mut listed = false;
    for &(value, required, rules) in suffixes.iter() {
        if value != suffix {
            continue;
        }
        listed = true;
        if required.is_some_and(|r| r != subtype) {
            continue;
        }
        if found.is_some() {
            return Err(Error::new(format!(
                "Suffix: {suffix} appears multiple times"
            )));
        }
        found = Some(rules);
    }
    match found {
        Some(rules) => Ok(RULES[rules]),
        None if listed => Err(Error::new(format!(
            "Suffix: {suffix} does not apply to the group it was associated with due to the \
             group's subType: {subtype}"
        ))),
        None => Err(Error::new(format!(
            "Suffix: {suffix} does not apply to the group it was associated with (type: \
             {group_type})"
        ))),
    }
}
