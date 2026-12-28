//! Substances that a tariff line names, and goods that chapter notes send
//! elsewhere. CAS numbers were added by chematic, not by Japan Customs.
use crate::text::fold;
use chemilva_core::Error;
use serde::Deserialize;

const SUBSTANCES: &str = include_str!("../data/substances.json");

#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Substance {
    pub cas: String,
    /// The subheading whose description names the substance.
    #[serde(default)]
    pub code: Option<String>,
    /// The subheading of its aqueous solution, where the tariff separates it.
    #[serde(default)]
    pub aqueous_code: Option<String>,
    /// A group caption that covers the substance when no line names it.
    #[serde(default)]
    pub covered_by: Option<String>,
    /// Where a chapter note sends it instead, when it is not in these chapters.
    #[serde(default)]
    pub excluded: Option<String>,
    pub names: Vec<String>,
    #[serde(default)]
    pub smiles: Option<String>,
}

#[derive(Debug, Clone)]
pub struct Substances(pub Vec<Substance>);

impl Substances {
    pub fn bundled() -> Result<Self, Error> {
        serde_json::from_str(SUBSTANCES)
            .map(Self)
            .map_err(|e| Error(e.to_string()))
    }

    pub(crate) fn by_cas(&self, cas: &str) -> Option<&Substance> {
        self.0.iter().find(|s| s.cas == cas)
    }

    pub(crate) fn by_name(&self, name: &str) -> Option<&Substance> {
        let name = fold(name);
        self.0
            .iter()
            .find(|s| s.names.iter().any(|n| fold(n) == name))
    }
}

/// CAS check digit: the digits weighted by position from the right, mod 10.
pub(crate) fn is_valid_cas(cas: &str) -> bool {
    let parts: Vec<_> = cas.split('-').collect();
    let [first, second, check] = parts[..] else {
        return false;
    };
    let digits = |s: &str| s.bytes().all(|b| b.is_ascii_digit());
    if !(2..=7).contains(&first.len()) || second.len() != 2 || check.len() != 1 {
        return false;
    }
    if !(digits(first) && digits(second) && digits(check)) {
        return false;
    }
    let sum: u32 = first
        .bytes()
        .chain(second.bytes())
        .rev()
        .zip(1..)
        .map(|(b, i)| u32::from(b - b'0') * i)
        .sum();
    sum % 10 == u32::from(check.as_bytes()[0] - b'0')
}
