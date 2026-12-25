//! Isotope specifications, `(2,2-2H2)` or `-d3` (`IsotopeSpecificationParser`).

use super::Error;
use super::tree::{NodeId, Tree};
use super::valency::atomic_number;

#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Isotope {
    pub element: u8,
    pub mass: u32,
    pub count: usize,
    pub locants: Option<Vec<String>>,
}

/// Locants written with a stray capital, `1A` for `1a`.
pub(crate) fn fix_locant_capitalisation(locant: &str) -> String {
    let bytes = locant.as_bytes();
    match bytes.split_last() {
        Some((b'A'..=b'G', digits))
            if !digits.is_empty() && digits.iter().all(u8::is_ascii_digit) =>
        {
            locant.to_ascii_lowercase()
        }
        _ => locant.to_string(),
    }
}

/// `17O2` as mass, element and an optional count.
fn parse_nuclide(text: &str) -> Option<(u32, u8, Option<usize>)> {
    let digits = text.len() - text.trim_start_matches(|c: char| c.is_ascii_digit()).len();
    let (mass, rest) = text.split_at(digits);
    let mut symbol = 1;
    if rest.as_bytes().get(1).is_some_and(u8::is_ascii_lowercase) {
        symbol = 2;
    }
    let (element, count) = (rest.get(..symbol)?, rest.get(symbol..)?);
    if !element.starts_with(|c: char| c.is_ascii_uppercase()) {
        return None;
    }
    Some((
        mass.parse().ok()?,
        atomic_number(element)?,
        parse_count(count)?,
    ))
}

fn parse_count(text: &str) -> Option<Option<usize>> {
    if text.is_empty() {
        return Some(None);
    }
    if !text.bytes().all(|b| b.is_ascii_digit()) {
        return None;
    }
    text.parse().ok().map(Some)
}

pub(crate) fn parse_isotope(tree: &Tree, element: NodeId) -> Result<Isotope, Error> {
    let text = tree.value(element);
    let malformed = || Error::new(format!("Malformed isotope specification: {text}"));
    let (head, tail) = match text.rsplit_once('-') {
        Some((head, tail)) => (Some(head), tail),
        None => (None, text.as_str()),
    };
    let (locants, nuclide) = match tree.attr(element, "type") {
        Some("boughtonSystem") => {
            // Always introduced by a hyphen: `-d` or `-2,2-d2`.
            let head = head.ok_or_else(malformed)?;
            let locants = if head.is_empty() {
                None
            } else {
                Some(head.strip_prefix('-').ok_or_else(malformed)?)
            };
            let nuclide = match tail.strip_prefix('d') {
                Some(count) => (2, 1, parse_count(count).ok_or_else(malformed)?),
                None => parse_nuclide(tail).ok_or_else(malformed)?,
            };
            (locants, nuclide)
        }
        Some("iupacSystem") => (head, parse_nuclide(tail).ok_or_else(malformed)?),
        _ => return Err(Error::new("Unsupported isotope specification syntax")),
    };
    let (mass, element, stated) = nuclide;
    let mut count = stated.unwrap_or(1);
    let locants = match locants {
        None => None,
        Some(list) => {
            if list.split(',').any(str::is_empty) {
                return Err(malformed());
            }
            let locants: Vec<String> = list.split(',').map(fix_locant_capitalisation).collect();
            if stated.is_none() {
                count = locants.len();
            } else if locants.len() != count {
                return Err(Error::new(
                    "Mismatch between number of locants and number of isotopes requested",
                ));
            }
            Some(locants)
        }
    };
    if count > 10_000 {
        return Err(Error::new("The name describes too many isotopes"));
    }
    Ok(Isotope {
        element,
        mass,
        count,
        locants,
    })
}
