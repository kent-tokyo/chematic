//! Portable, checked pharmacophore fingerprint records.
//!
//! The JSON representation is compatible with Python's
//! `PharmacophoreFingerprintRecord.to_dict()` (schema 1). Version and
//! dimension must be supplied for legacy raw fingerprints; they cannot be
//! recovered from the bytes, and this type does not authenticate provenance.

use std::fmt;

use serde::{Deserialize, Deserializer, Serialize, Serializer};

use crate::{BitVec2048, PharmacophoreFpVersion};

const FORMAT: &str = "chematic.pharmacophore";
const SCHEMA: u32 = 1;
const BYTES: usize = 256;

/// Dimensionality of the distances encoded in a pharmacophore fingerprint.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum PharmacophoreDimension {
    /// Topological distances.
    #[serde(rename = "2d")]
    TwoD,
    /// Euclidean distances.
    #[serde(rename = "3d")]
    ThreeD,
}

/// Error reading, constructing, or comparing pharmacophore records.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PharmacophoreRecordError(&'static str);

impl fmt::Display for PharmacophoreRecordError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.0)
    }
}
impl std::error::Error for PharmacophoreRecordError {}

/// Packed fingerprint with the metadata needed for safe comparison.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PharmacophoreFingerprintRecord {
    bits: [u8; BYTES],
    dimension: PharmacophoreDimension,
    layout_version: PharmacophoreFpVersion,
    generator_version: Option<String>,
}

impl PharmacophoreFingerprintRecord {
    /// Wrap a fingerprint with its known dimensionality, layout and optional
    /// nonempty generator version. Metadata is supplied by the caller.
    pub fn new(
        bits: &[u8],
        dimension: PharmacophoreDimension,
        layout_version: PharmacophoreFpVersion,
        generator_version: Option<String>,
    ) -> Result<Self, PharmacophoreRecordError> {
        let bits = bits.try_into().map_err(|_| {
            PharmacophoreRecordError("pharmacophore fingerprint must contain 256 bytes")
        })?;
        if generator_version.as_deref() == Some("") {
            return Err(PharmacophoreRecordError(
                "generator_version must be nonempty or null",
            ));
        }
        Ok(Self {
            bits,
            dimension,
            layout_version,
            generator_version,
        })
    }

    /// Wrap a generated fixed-width fingerprint, using its little-endian bytes.
    pub fn from_fingerprint(
        fingerprint: &BitVec2048,
        dimension: PharmacophoreDimension,
        layout_version: PharmacophoreFpVersion,
        generator_version: Option<String>,
    ) -> Result<Self, PharmacophoreRecordError> {
        Self::new(
            &fingerprint.to_le_bytes(),
            dimension,
            layout_version,
            generator_version,
        )
    }

    /// The 256 packed little-endian bytes.
    pub fn bits(&self) -> &[u8; BYTES] {
        &self.bits
    }
    /// Encoded distance dimensionality.
    pub fn dimension(&self) -> PharmacophoreDimension {
        self.dimension
    }
    /// Encoded bit-layout version.
    pub fn layout_version(&self) -> PharmacophoreFpVersion {
        self.layout_version
    }
    /// Caller-supplied generator provenance, if known.
    pub fn generator_version(&self) -> Option<&str> {
        self.generator_version.as_deref()
    }

    /// Tanimoto similarity, rejecting different dimensions or layout versions.
    /// Generator version is provenance and does not affect compatibility.
    pub fn tanimoto(&self, other: &Self) -> Result<f64, PharmacophoreRecordError> {
        if self.dimension != other.dimension || self.layout_version != other.layout_version {
            return Err(PharmacophoreRecordError(
                "pharmacophore fingerprint dimensions and layout versions must match",
            ));
        }
        let (intersection, union) = self
            .bits
            .iter()
            .zip(other.bits.iter())
            .fold((0u32, 0u32), |(i, u), (a, b)| {
                (i + (a & b).count_ones(), u + (a | b).count_ones())
            });
        Ok(if union == 0 {
            1.0
        } else {
            f64::from(intersection) / f64::from(union)
        })
    }
}

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct WireRecord {
    format: String,
    schema_version: u32,
    dimension: PharmacophoreDimension,
    layout_version: u32,
    // Without deserialize_with, serde treats a missing Option as null. Python
    // requires this key to be present even when its value is null.
    #[serde(deserialize_with = "deserialize_generator")]
    generator_version: Option<String>,
    bits_hex: String,
}

fn deserialize_generator<'de, D: Deserializer<'de>>(d: D) -> Result<Option<String>, D::Error> {
    Option::<String>::deserialize(d)
}

impl Serialize for PharmacophoreFingerprintRecord {
    fn serialize<S: Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        const HEX: &[u8; 16] = b"0123456789abcdef";
        let mut hex = String::with_capacity(BYTES * 2);
        for b in self.bits {
            hex.push(char::from(HEX[(b >> 4) as usize]));
            hex.push(char::from(HEX[(b & 15) as usize]));
        }
        WireRecord {
            format: FORMAT.into(),
            schema_version: SCHEMA,
            dimension: self.dimension,
            layout_version: self.layout_version.number(),
            generator_version: self.generator_version.clone(),
            bits_hex: hex,
        }
        .serialize(serializer)
    }
}

impl<'de> Deserialize<'de> for PharmacophoreFingerprintRecord {
    fn deserialize<D: Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        use serde::de::Error;
        let wire = WireRecord::deserialize(deserializer)?;
        if wire.format != FORMAT {
            return Err(D::Error::custom("unrecognized fingerprint format"));
        }
        if wire.schema_version != SCHEMA {
            return Err(D::Error::custom("unsupported fingerprint record schema"));
        }
        let version = PharmacophoreFpVersion::from_number(wire.layout_version)
            .ok_or_else(|| D::Error::custom("unsupported pharmacophore layout version"))?;
        let hex = wire.bits_hex.as_bytes();
        if hex.len() != BYTES * 2 {
            return Err(D::Error::custom(
                "bits_hex must contain exactly 512 hexadecimal characters",
            ));
        }
        let mut bytes = [0u8; BYTES];
        fn nibble(byte: u8) -> Option<u8> {
            match byte {
                b'0'..=b'9' => Some(byte - b'0'),
                b'a'..=b'f' => Some(byte - b'a' + 10),
                b'A'..=b'F' => Some(byte - b'A' + 10),
                _ => None,
            }
        }
        for (i, byte) in bytes.iter_mut().enumerate() {
            let hi = nibble(hex[i * 2]).ok_or_else(|| D::Error::custom("invalid bits_hex"))?;
            let lo = nibble(hex[i * 2 + 1]).ok_or_else(|| D::Error::custom("invalid bits_hex"))?;
            *byte = (hi << 4) | lo;
        }
        Self::new(&bytes, wire.dimension, version, wire.generator_version).map_err(D::Error::custom)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::{Value, json};

    fn record(
        dim: PharmacophoreDimension,
        ver: PharmacophoreFpVersion,
    ) -> PharmacophoreFingerprintRecord {
        let mut fingerprint = BitVec2048::new();
        for i in [0, 7, 8, 71, 2047] {
            fingerprint.set(i);
        }
        PharmacophoreFingerprintRecord::from_fingerprint(
            &fingerprint,
            dim,
            ver,
            Some("1.2.13".into()),
        )
        .unwrap()
    }

    #[test]
    fn schema_roundtrips_and_preserves_python_bit_order() {
        let original = record(PharmacophoreDimension::TwoD, PharmacophoreFpVersion::V2);
        let json = serde_json::to_value(&original).unwrap();
        assert_eq!(json["format"], "chematic.pharmacophore");
        assert_eq!(json["schema_version"], 1);
        assert_eq!(json["dimension"], "2d");
        assert_eq!(json["layout_version"], 2);
        let bits = json["bits_hex"].as_str().unwrap();
        assert_eq!(&bits[0..4], "8101");
        assert_eq!(&bits[510..512], "80");
        assert_eq!(
            serde_json::from_value::<PharmacophoreFingerprintRecord>(json).unwrap(),
            original
        );
        assert_eq!(original.tanimoto(&original).unwrap(), 1.0);
    }

    #[test]
    fn rejects_mixed_or_malformed_records() {
        let r = record(PharmacophoreDimension::TwoD, PharmacophoreFpVersion::V1);
        let v2 = record(PharmacophoreDimension::TwoD, PharmacophoreFpVersion::V2);
        let dim = record(PharmacophoreDimension::ThreeD, PharmacophoreFpVersion::V1);
        assert!(r.tanimoto(&v2).is_err());
        assert!(r.tanimoto(&dim).is_err());
        assert!(
            PharmacophoreFingerprintRecord::new(
                &[0u8; 255],
                PharmacophoreDimension::TwoD,
                PharmacophoreFpVersion::V1,
                None
            )
            .is_err()
        );
        let base = serde_json::to_value(r).unwrap();
        for (key, value) in [
            ("format", json!("other")),
            ("schema_version", json!(true)),
            ("schema_version", json!(2)),
            ("dimension", json!("4d")),
            ("layout_version", json!(3)),
            ("generator_version", json!("")),
            ("generator_version", json!(123)),
            ("bits_hex", json!("x".repeat(512))),
            ("bits_hex", json!("00")),
        ] {
            let mut v = base.clone();
            v[key] = value;
            assert!(
                serde_json::from_value::<PharmacophoreFingerprintRecord>(v).is_err(),
                "{key}"
            );
        }
        let mut missing = base.clone();
        missing.as_object_mut().unwrap().remove("generator_version");
        assert!(serde_json::from_value::<PharmacophoreFingerprintRecord>(missing).is_err());
        let mut extra = base;
        extra["unknown"] = Value::Bool(true);
        assert!(serde_json::from_value::<PharmacophoreFingerprintRecord>(extra).is_err());
    }

    #[test]
    fn tanimoto_uses_bytes_and_ignores_generator_provenance() {
        let a = PharmacophoreFingerprintRecord::new(
            &[0; 256],
            PharmacophoreDimension::TwoD,
            PharmacophoreFpVersion::V2,
            None,
        )
        .unwrap();
        let mut one = [0; 256];
        one[8] = 0x80;
        let b = PharmacophoreFingerprintRecord::new(
            &one,
            PharmacophoreDimension::TwoD,
            PharmacophoreFpVersion::V2,
            Some("other".into()),
        )
        .unwrap();
        assert_eq!(a.tanimoto(&a).unwrap(), 1.0);
        assert_eq!(a.tanimoto(&b).unwrap(), 0.0);
        assert_eq!(b.tanimoto(&b).unwrap(), 1.0);
    }
}
