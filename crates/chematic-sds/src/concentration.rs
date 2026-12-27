//! Keep JSON concentration precision explicit before floating-point parsing.
//! Valid percentages use at most nine decimal places, matching mixture rules.
use crate::{Basis, Concentration};
use serde::{Deserialize, Deserializer, Serialize, Serializer, ser::SerializeStruct};
use serde_json::value::RawValue;

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Wire {
    min: Box<RawValue>,
    max: Box<RawValue>,
    basis: Basis,
}

fn read(raw: &RawValue) -> Result<f64, String> {
    let text = raw.get();
    let mut parts = text.split(['e', 'E']);
    let coefficient = parts.next().unwrap_or("");
    let exponent = parts
        .next()
        .map(str::parse::<i32>)
        .transpose()
        .map_err(|_| "invalid concentration exponent")?
        .unwrap_or(0);
    let fractional = coefficient.split('.').nth(1).map_or(0, str::len) as i64;
    let trailing = coefficient.bytes().rev().take_while(|&b| b == b'0').count() as i64;
    if fractional - i64::from(exponent) - trailing > 9 {
        return Err("SDS concentration exceeds nine significant fractional decimal places; no implicit rounding".into());
    }
    text.parse::<f64>()
        .map_err(|_| "SDS concentration must be a JSON number".into())
}

pub(crate) fn decimal(value: f64) -> Result<String, String> {
    if !value.is_finite() {
        return Err("nonfinite concentration".into());
    }
    if value == 0.0 {
        return Ok("0".into());
    }
    let fixed = format!("{value:.9}");
    if fixed.parse::<f64>().ok() != Some(value) {
        return Err("concentration exceeds nine decimal places; no implicit rounding".into());
    }
    Ok(fixed.trim_end_matches('0').trim_end_matches('.').into())
}

impl<'de> Deserialize<'de> for Concentration {
    fn deserialize<D: Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
        let wire = Wire::deserialize(d)?;
        Ok(Self {
            min: read(&wire.min).map_err(serde::de::Error::custom)?,
            max: read(&wire.max).map_err(serde::de::Error::custom)?,
            basis: wire.basis,
        })
    }
}

impl Serialize for Concentration {
    fn serialize<S: Serializer>(&self, s: S) -> Result<S::Ok, S::Error> {
        let min = RawValue::from_string(decimal(self.min).map_err(serde::ser::Error::custom)?)
            .map_err(serde::ser::Error::custom)?;
        let max = RawValue::from_string(decimal(self.max).map_err(serde::ser::Error::custom)?)
            .map_err(serde::ser::Error::custom)?;
        let mut out = s.serialize_struct("Concentration", 3)?;
        out.serialize_field("min", &min)?;
        out.serialize_field("max", &max)?;
        out.serialize_field("basis", &self.basis)?;
        out.end()
    }
}
