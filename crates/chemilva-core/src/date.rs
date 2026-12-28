use crate::Error;
use serde::{Deserialize, Deserializer, Serialize};
use std::{fmt, str::FromStr};

/// A validated Gregorian date, serialized as `YYYY-MM-DD`.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Serialize)]
#[serde(transparent)]
pub struct Date(String);

impl FromStr for Date {
    type Err = Error;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        let b = s.as_bytes();
        if b.len() != 10
            || b[4] != b'-'
            || b[7] != b'-'
            || !b
                .iter()
                .enumerate()
                .all(|(i, c)| i == 4 || i == 7 || c.is_ascii_digit())
        {
            return Err(Error("date must be YYYY-MM-DD".into()));
        }
        let y: u32 = s[..4].parse().map_err(|_| Error("invalid year".into()))?;
        let m: usize = s[5..7].parse().map_err(|_| Error("invalid month".into()))?;
        let d: u32 = s[8..].parse().map_err(|_| Error("invalid day".into()))?;
        let leap = y.is_multiple_of(4) && (!y.is_multiple_of(100) || y.is_multiple_of(400));
        let days = [
            0,
            31,
            if leap { 29 } else { 28 },
            31,
            30,
            31,
            30,
            31,
            31,
            30,
            31,
            30,
            31,
        ];
        if y == 0 || m == 0 || m > 12 || d == 0 || d > days[m] {
            return Err(Error("invalid Gregorian date".into()));
        }
        Ok(Self(s.into()))
    }
}

impl<'de> Deserialize<'de> for Date {
    fn deserialize<D: Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        String::deserialize(deserializer)?
            .parse()
            .map_err(serde::de::Error::custom)
    }
}

impl fmt::Display for Date {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.0)
    }
}
