//! C-style number parsing and printing for the wasm32 C library shim
//! (`wasm_libc.rs`), kept apart so it is tested on every target.

/// The length of the longest prefix of `s` that C's `strtod` accepts.
pub(crate) fn float_prefix(s: &[u8]) -> usize {
    let mut i = 0;
    if matches!(s.first(), Some(b'+' | b'-')) {
        i += 1;
    }
    let rest = &s[i..];
    for word in [&b"infinity"[..], b"inf", b"nan"] {
        if rest.len() >= word.len() && rest[..word.len()].eq_ignore_ascii_case(word) {
            return i + word.len();
        }
    }
    let digits = |from: usize| s[from..].iter().take_while(|c| c.is_ascii_digit()).count();
    let whole = digits(i);
    i += whole;
    let mut fraction = 0;
    if s.get(i) == Some(&b'.') {
        fraction = digits(i + 1);
        if whole + fraction > 0 {
            i += 1 + fraction;
        }
    }
    if whole + fraction == 0 {
        return 0;
    }
    if matches!(s.get(i), Some(b'e' | b'E')) {
        let mut j = i + 1;
        if matches!(s.get(j), Some(b'+' | b'-')) {
            j += 1;
        }
        let exponent = digits(j);
        if exponent > 0 {
            i = j + exponent;
        }
    }
    i
}

/// C's `%e` from Rust's `{:e}`: `1.5e2` becomes `1.500000e+02`.
fn exponential(v: f64, precision: usize, upper: bool, alternate: bool) -> String {
    let text = format!("{v:.precision$e}");
    let (mantissa, exponent) = text.split_once('e').expect("exponent");
    let exponent: i32 = exponent.parse().expect("exponent digits");
    let point = if alternate && precision == 0 { "." } else { "" };
    let sign = if exponent < 0 { '-' } else { '+' };
    let e = if upper { 'E' } else { 'e' };
    format!("{mantissa}{point}{e}{sign}{:02}", exponent.abs())
}

/// C's `%f`, `%e` and `%g` for a non-negative (or NaN) value.
pub(crate) fn format_double(v: f64, conv: u8, precision: usize, alternate: bool) -> String {
    let upper = conv.is_ascii_uppercase();
    if !v.is_finite() {
        let word = if v.is_nan() { "nan" } else { "inf" };
        return if upper {
            word.to_ascii_uppercase()
        } else {
            word.into()
        };
    }
    match conv.to_ascii_lowercase() {
        b'f' => {
            let mut text = format!("{v:.precision$}");
            if alternate && precision == 0 {
                text.push('.');
            }
            text
        }
        b'e' => exponential(v, precision, upper, alternate),
        _ => {
            let p = precision.max(1);
            let x: i32 = format!("{v:.*e}", p - 1)
                .split_once('e')
                .and_then(|(_, e)| e.parse().ok())
                .unwrap_or(0);
            let mut text = if x < -4 || x >= p as i32 {
                exponential(v, p - 1, upper, alternate)
            } else {
                format!("{v:.*}", (p as i32 - 1 - x) as usize)
            };
            if !alternate {
                let (body, tail) = match text.find(['e', 'E']) {
                    Some(at) => text.split_at(at),
                    None => (text.as_str(), ""),
                };
                if body.contains('.') {
                    let body = body.trim_end_matches('0').trim_end_matches('.');
                    text = format!("{body}{tail}");
                }
            }
            text
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{float_prefix, format_double};

    #[test]
    fn formats_like_c() {
        let cases = [
            (1.5, b'f', 6, "1.500000"),
            (150.0, b'e', 6, "1.500000e+02"),
            (0.000123, b'g', 6, "0.000123"),
            (0.0000123, b'g', 6, "1.23e-05"),
            (123456789.0, b'g', 6, "1.23457e+08"),
            (100.0, b'g', 6, "100"),
            (0.0, b'g', 6, "0"),
            (2.5, b'f', 0, "2"),
        ];
        for (v, conv, p, want) in cases {
            assert_eq!(
                format_double(v, conv, p, false),
                want,
                "{v} %{}",
                conv as char
            );
        }
    }

    #[test]
    fn formats_special_values_and_alternate_forms() {
        assert_eq!(format_double(f64::NAN, b'f', 6, false), "nan");
        assert_eq!(format_double(f64::INFINITY, b'G', 6, false), "INF");
        assert_eq!(format_double(f64::INFINITY, b'e', 6, false), "inf");
        assert_eq!(format_double(2.0, b'f', 0, true), "2.");
        assert_eq!(format_double(3.0, b'e', 0, true), "3.e+00");
        assert_eq!(format_double(0.5, b'G', 3, false), "0.5");
        assert_eq!(format_double(1.0e-7, b'G', 3, false), "1E-07");
        assert_eq!(format_double(0.5, b'g', 3, true), "0.500");
        assert_eq!(format_double(5.0, b'g', 1, false), "5");
    }

    #[test]
    fn finds_float_prefix() {
        for (s, n) in [
            ("1.5e3x", 5),
            ("-.5", 3),
            ("1e", 1),
            ("2e+5", 4),
            ("2e-x", 1),
            ("NaN", 3),
            (".", 0),
            ("inf", 3),
            ("x", 0),
        ] {
            assert_eq!(float_prefix(s.as_bytes()), n, "{s}");
        }
    }
}
