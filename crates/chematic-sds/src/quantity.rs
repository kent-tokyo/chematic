//! Read published property values with units for comparison. The source
//! notation is never rewritten; anything not fully understood is undetermined.

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum QuantityComparison {
    Equal,
    /// Differ by no more than half the last digit of the less precise value.
    EqualWithinRounding,
    Different,
    Undetermined,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Dimension {
    MassPerVolume,
    Temperature,
    Pressure,
    KinematicViscosity,
    DynamicViscosity,
    MolarMass,
    Fraction,
    MassFraction,
    VolumeFraction,
    Dimensionless,
}

/// `base = value * scale + offset`
struct Unit {
    dimension: Dimension,
    scale: f64,
    offset: f64,
}

fn unit(text: &str) -> Option<Unit> {
    use Dimension::*;
    let key: String = fold(text)
        .chars()
        .filter(|c| !c.is_whitespace())
        .collect::<String>()
        .replace('³', "3")
        .replace('²', "2")
        .replace('^', "")
        .replace(['·', '・', '⋅', '*'], ".")
        .replace(['µ', 'μ'], "u");
    let (dimension, scale, offset) = match key.as_str() {
        "g/cm3" | "g/ml" | "kg/l" => (MassPerVolume, 1000.0, 0.0),
        "kg/m3" | "g/l" => (MassPerVolume, 1.0, 0.0),
        "mg/l" | "g/m3" => (MassPerVolume, 1e-3, 0.0),
        "mg/m3" => (MassPerVolume, 1e-6, 0.0),
        "ug/m3" => (MassPerVolume, 1e-9, 0.0),
        "mg/cm3" => (MassPerVolume, 1.0, 0.0),
        "k" | "K" => (Temperature, 1.0, 0.0),
        "°c" | "℃" | "°C" => (Temperature, 1.0, 273.15),
        "°f" | "℉" | "°F" => (Temperature, 5.0 / 9.0, 273.15 - 32.0 * 5.0 / 9.0),
        "pa" => (Pressure, 1.0, 0.0),
        "hpa" | "mbar" => (Pressure, 100.0, 0.0),
        "kpa" => (Pressure, 1000.0, 0.0),
        "bar" => (Pressure, 1e5, 0.0),
        "atm" => (Pressure, 101_325.0, 0.0),
        "mmhg" => (Pressure, 133.322_387_415, 0.0),
        "torr" => (Pressure, 101_325.0 / 760.0, 0.0),
        "psi" => (Pressure, 6_894.757_293_168, 0.0),
        "mm2/s" | "cst" => (KinematicViscosity, 1e-6, 0.0),
        "st" => (KinematicViscosity, 1e-4, 0.0),
        "m2/s" => (KinematicViscosity, 1.0, 0.0),
        "mpa.s" | "mpas" | "cp" => (DynamicViscosity, 1e-3, 0.0),
        "pa.s" | "pas" => (DynamicViscosity, 1.0, 0.0),
        "g/mol" | "kg/kmol" => (MolarMass, 1.0, 0.0),
        "%" => (Fraction, 1e-2, 0.0),
        "ppm" => (Fraction, 1e-6, 0.0),
        "ppb" => (Fraction, 1e-9, 0.0),
        "wt%" | "mass%" | "質量%" | "重量%" => (MassFraction, 1e-2, 0.0),
        "vol%" | "体積%" | "容量%" => (VolumeFraction, 1e-2, 0.0),
        "" | "-" | "dimensionless" | "無次元" => (Dimensionless, 1.0, 0.0),
        _ => return None,
    };
    Some(Unit {
        dimension,
        scale,
        offset,
    })
}

/// Full-width ASCII to ASCII, lowercase except the unit letter `K`.
fn fold(text: &str) -> String {
    text.trim()
        .chars()
        .map(|c| match c {
            '\u{FF01}'..='\u{FF5E}' => char::from_u32(c as u32 - 0xFEE0).unwrap_or(c),
            '\u{2212}' => '-',
            _ => c,
        })
        .flat_map(|c| {
            if c == 'K' {
                vec![c]
            } else {
                c.to_lowercase().collect()
            }
        })
        .collect()
}

#[derive(Debug, Clone, Copy)]
struct Number {
    value: f64,
    /// Half of the last written decimal place.
    half_digit: f64,
}

#[derive(Debug, Clone, Copy)]
struct Bound {
    number: Number,
    inclusive: bool,
}

#[derive(Debug, Clone, Copy)]
struct Range {
    lower: Option<Bound>,
    upper: Option<Bound>,
    approximate: bool,
}

fn number(text: &str) -> Option<Number> {
    let text = strip_grouping(text.trim())?;
    let text = text.replace("×10^", "e").replace("x10^", "e");
    let text = text.replace("×10", "e").replace("x10", "e");
    let mut parts = text.splitn(2, 'e');
    let mantissa = parts.next()?;
    let exponent: i32 = match parts.next() {
        Some(e) => e.parse().ok()?,
        None => 0,
    };
    let digits = mantissa.trim_start_matches(['+', '-']);
    if digits.is_empty() || !digits.chars().all(|c| c.is_ascii_digit() || c == '.') {
        return None;
    }
    let value: f64 = format!("{mantissa}e{exponent}").parse().ok()?;
    let decimals = mantissa.split('.').nth(1).map_or(0, str::len) as i32;
    value.is_finite().then(|| Number {
        value,
        half_digit: 0.5 * 10f64.powi(exponent - decimals),
    })
}

/// Accept `1,200` grouping; a decimal comma such as `1,2` stays unreadable.
fn strip_grouping(text: &str) -> Option<String> {
    if !text.contains(',') {
        return Some(text.into());
    }
    let whole = text.split('.').next()?;
    let mut groups = whole.trim_start_matches(['+', '-']).split(',');
    let first = groups.next()?;
    let ok = (1..=3).contains(&first.len())
        && first != "0"
        && groups.all(|g| g.len() == 3 && g.bytes().all(|b| b.is_ascii_digit()));
    ok.then(|| text.replace(',', ""))
}

/// Which side a one-sided expression bounds, and whether it includes the value.
const PREFIX: [(&str, bool, bool); 8] = [
    (">=", true, true),
    ("<=", false, true),
    ("≥", true, true),
    ("≤", false, true),
    ("≧", true, true),
    ("≦", false, true),
    (">", true, false),
    ("<", false, false),
];
const SUFFIX: [(&str, bool, bool); 4] = [
    ("以上", true, true),
    ("以下", false, true),
    ("超", true, false),
    ("未満", false, false),
];

fn one_sided(text: &str) -> Option<Range> {
    let prefixed = PREFIX
        .iter()
        .find_map(|&(mark, lower, inclusive)| Some((text.strip_prefix(mark)?, lower, inclusive)));
    let (rest, lower, inclusive) = prefixed.or_else(|| {
        SUFFIX.iter().find_map(|&(mark, lower, inclusive)| {
            Some((text.strip_suffix(mark)?, lower, inclusive))
        })
    })?;
    let bound = Bound {
        number: number(rest)?,
        inclusive,
    };
    Some(Range {
        lower: lower.then_some(bound),
        upper: (!lower).then_some(bound),
        approximate: false,
    })
}

fn range(text: &str) -> Option<Range> {
    let text = fold(text);
    let approx = ["約", "ca.", "approx.", "approx", "≈", "~"]
        .iter()
        .find_map(|mark| text.strip_prefix(mark));
    if let Some(rest) = approx {
        let mut range = range(rest)?;
        range.approximate = true;
        return Some(range);
    }
    if let Some(found) = one_sided(&text) {
        return Some(found);
    }
    let exact = |number| Bound {
        number,
        inclusive: true,
    };
    let split = ["〜", "~", "–", "—", " to ", " - "]
        .iter()
        .find_map(|mark| text.split_once(mark));
    let (low, high) = match split {
        Some((low, high)) => (number(low)?, number(high)?),
        None => {
            let single = number(&text)?;
            (single, single)
        }
    };
    (low.value <= high.value).then(|| Range {
        lower: Some(exact(low)),
        upper: Some(exact(high)),
        approximate: false,
    })
}

enum Match {
    Exact,
    Rounded,
    Differs,
}

fn bound(a: Option<Bound>, ua: &Unit, b: Option<Bound>, ub: &Unit) -> Match {
    let (a, b) = match (a, b) {
        (None, None) => return Match::Exact,
        (Some(a), Some(b)) if a.inclusive == b.inclusive => (a.number, b.number),
        _ => return Match::Differs,
    };
    let left = a.value * ua.scale + ua.offset;
    let right = b.value * ub.scale + ub.offset;
    let gap = (left - right).abs();
    let slack = 1e-9 * left.abs().max(right.abs());
    if gap <= slack {
        return Match::Exact;
    }
    let tolerance = (a.half_digit * ua.scale).max(b.half_digit * ub.scale);
    if gap <= tolerance + slack {
        Match::Rounded
    } else {
        Match::Differs
    }
}

/// Compare two published values, each with its own explicit unit.
pub fn compare_quantities(a: &str, a_unit: &str, b: &str, b_unit: &str) -> QuantityComparison {
    use QuantityComparison::*;
    let (Some(ua), Some(ub), Some(x), Some(y)) = (unit(a_unit), unit(b_unit), range(a), range(b))
    else {
        return Undetermined;
    };
    if ua.dimension != ub.dimension || x.approximate != y.approximate {
        return Undetermined;
    }
    match (
        bound(x.lower, &ua, y.lower, &ub),
        bound(x.upper, &ua, y.upper, &ub),
    ) {
        (Match::Differs, _) | (_, Match::Differs) => Different,
        (Match::Exact, Match::Exact) => Equal,
        _ => EqualWithinRounding,
    }
}

/// Lowest and highest °C a stated temperature allows; an open side is infinite.
pub(crate) fn celsius_bounds(value: &str, unit_text: &str) -> Option<(f64, f64)> {
    let (u, found) = (unit(unit_text)?, range(value)?);
    if u.dimension != Dimension::Temperature || found.approximate {
        return None;
    }
    let celsius = |side: Option<Bound>, open: f64| {
        side.map_or(open, |b| {
            let value = b.number.value * u.scale + u.offset - 273.15;
            (value * 1e6).round() / 1e6
        })
    };
    Some((
        celsius(found.lower, f64::NEG_INFINITY),
        celsius(found.upper, f64::INFINITY),
    ))
}
