use chemilva_core::Error;
use serde::{Deserialize, Serialize, Serializer};
use std::{fmt, str::FromStr};

/// The level of a tariff code. The first three are international (HS); the
/// nine-digit statistical code is national and differs by trade direction.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Level {
    Chapter,
    Heading,
    Subheading,
    Statistical,
}

/// A 2, 4, 6 or 9 digit code, stored without punctuation.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Code(String);

impl Code {
    pub fn as_str(&self) -> &str {
        &self.0
    }

    pub fn level(&self) -> Level {
        match self.0.len() {
            2 => Level::Chapter,
            4 => Level::Heading,
            6 => Level::Subheading,
            _ => Level::Statistical,
        }
    }

    /// The two-digit chapter.
    pub fn chapter(&self) -> &str {
        &self.0[..2]
    }

    /// The next level up, `None` for a chapter.
    pub fn parent(&self) -> Option<Code> {
        let len = match self.0.len() {
            4 => 2,
            6 => 4,
            9 => 6,
            _ => return None,
        };
        Some(Code(self.0[..len].into()))
    }
}

/// Accepts `29`, `29.14`, `2914.11`, `2914.11-000` and the same digits alone.
impl FromStr for Code {
    type Err = Error;

    fn from_str(s: &str) -> Result<Self, Error> {
        let s = s.trim();
        let invalid = || Error(format!("invalid HS or statistical code: {s}"));
        let mut digits = String::new();
        for (i, c) in s.chars().enumerate() {
            match c {
                '0'..='9' => digits.push(c),
                // Punctuation is only accepted where the tariff prints it.
                '.' if i == 2 || i == 4 => {}
                '-' | ' ' if digits.len() == 6 => {}
                _ => return Err(invalid()),
            }
        }
        if matches!(digits.len(), 2 | 4 | 6 | 9) {
            Ok(Self(digits))
        } else {
            Err(invalid())
        }
    }
}

impl fmt::Display for Code {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.0)
    }
}

impl Serialize for Code {
    fn serialize<S: Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        serializer.serialize_str(&self.0)
    }
}

impl<'de> Deserialize<'de> for Code {
    fn deserialize<D: serde::Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        String::deserialize(deserializer)?
            .parse()
            .map_err(serde::de::Error::custom)
    }
}
