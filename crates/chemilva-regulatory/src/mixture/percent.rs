use crate::Error;
use serde::{Deserialize, Deserializer, Serialize, Serializer};
use std::{fmt, str::FromStr};
/// Exact percent with at most nine fractional digits. JSON is a decimal string.
/// This avoids rounding 0.1 + 0.2 across a legal threshold at 0.3 percent.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub struct Percent(pub(crate) u64);
pub(crate) const SCALE: u64 = 1_000_000_000;
pub(crate) const FULL: u64 = 100 * SCALE;
impl Percent {
    pub fn zero() -> Self {
        Self(0)
    }
    pub fn full() -> Self {
        Self(FULL)
    }
}
impl FromStr for Percent {
    type Err = Error;
    fn from_str(s: &str) -> Result<Self, Error> {
        let mut parts = s.split('.');
        let whole = parts.next().unwrap_or("");
        let frac = parts.next().unwrap_or("");
        if parts.next().is_some()
            || whole.is_empty()
            || !whole.bytes().all(|b| b.is_ascii_digit())
            || frac.len() > 9
            || !frac.bytes().all(|b| b.is_ascii_digit())
            || (s.contains('.') && frac.is_empty())
        {
            return Err(Error(
                "percent must be an unsigned decimal with at most 9 fractional digits".into(),
            ));
        }
        let integer: u64 = whole
            .parse()
            .map_err(|_| Error("percent out of range".into()))?;
        let fractional: u64 = if frac.is_empty() {
            0
        } else {
            frac.parse().map_err(|_| Error("invalid percent".into()))?
        };
        let units = integer
            .checked_mul(SCALE)
            .and_then(|n| n.checked_add(fractional * 10u64.pow(9 - frac.len() as u32)))
            .filter(|&n| n <= FULL)
            .ok_or_else(|| Error("percent outside [0,100]".into()))?;
        Ok(Self(units))
    }
}
impl fmt::Display for Percent {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let whole = self.0 / SCALE;
        let frac = self.0 % SCALE;
        if frac == 0 {
            write!(f, "{whole}")
        } else {
            write!(f, "{whole}.{}", format!("{frac:09}").trim_end_matches('0'))
        }
    }
}
impl Serialize for Percent {
    fn serialize<S: Serializer>(&self, s: S) -> Result<S::Ok, S::Error> {
        s.serialize_str(&self.to_string())
    }
}
impl<'de> Deserialize<'de> for Percent {
    fn deserialize<D: Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
        String::deserialize(d)?
            .parse()
            .map_err(serde::de::Error::custom)
    }
}
