//! Shared checks for numeric tokens in text formats.
//!
//! Several readers accept the same strict decimal grammar and refuse values
//! that silently underflow to zero. These helpers keep one copy of each rule;
//! every caller still owns its typed error and message.

/// Plain decimal grammar: optional sign, digits with an optional fraction
/// (at least one digit overall), and an optional `e`/`E` exponent with at
/// least one digit. No implied decimals, Fortran `D` exponents, `inf` or
/// `nan` are accepted.
pub(crate) fn is_plain_decimal(s: &str) -> bool {
    let bytes = s.as_bytes();
    let mut i = usize::from(matches!(bytes.first(), Some(b'+' | b'-')));
    let mut digits = 0;
    while bytes.get(i).is_some_and(u8::is_ascii_digit) {
        i += 1;
        digits += 1;
    }
    if bytes.get(i) == Some(&b'.') {
        i += 1;
        while bytes.get(i).is_some_and(u8::is_ascii_digit) {
            i += 1;
            digits += 1;
        }
    }
    if digits == 0 {
        return false;
    }
    if matches!(bytes.get(i), Some(b'e' | b'E')) {
        i += 1;
        if matches!(bytes.get(i), Some(b'+' | b'-')) {
            i += 1;
        }
        let start = i;
        while bytes.get(i).is_some_and(u8::is_ascii_digit) {
            i += 1;
        }
        if i == start {
            return false;
        }
    }
    i == bytes.len()
}

/// Why [`parse_bounded_decimal`] refused a token.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum BoundedDecimalError {
    /// Longer than 256 bytes or not [`is_plain_decimal`].
    Token,
    /// `str::parse` refused the token.
    Parse,
    /// Not finite, or underflowed to zero.
    Range,
}

/// Parse a plain decimal of at most 256 bytes that neither overflows nor
/// underflows binary64.
pub(crate) fn parse_bounded_decimal(token: &str) -> Result<f64, BoundedDecimalError> {
    if token.len() > 256 || !is_plain_decimal(token) {
        return Err(BoundedDecimalError::Token);
    }
    let value: f64 = token.parse().map_err(|_| BoundedDecimalError::Parse)?;
    if !value.is_finite() || underflowed_to_zero(token, value) {
        return Err(BoundedDecimalError::Range);
    }
    Ok(value)
}

/// `true` when `value` parsed from `token` is zero although the mantissa
/// (the text before any `e`/`E`/`d`/`D` exponent marker) has a nonzero digit,
/// i.e. the decimal underflowed binary64.
pub(crate) fn underflowed_to_zero(token: &str, value: f64) -> bool {
    value == 0.0
        && token
            .split(['e', 'E', 'd', 'D'])
            .next()
            .unwrap_or("")
            .bytes()
            .any(|b| matches!(b, b'1'..=b'9'))
}

/// Parse a floating-point token after translating Fortran exponent markers.
/// Callers decide whether non-finite values or underflow are permitted.
pub(crate) fn parse_fortran_float(text: &str) -> Result<f64, std::num::ParseFloatError> {
    text.replace(['D', 'd'], "E").parse::<f64>()
}

/// Why [`parse_fortran_real`] refused a token.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum FortranRealError {
    /// The token is not a Rust-parseable real after `D` -> `e`.
    Invalid,
    /// The token parsed to an infinity or NaN.
    NonFinite,
}

/// Parse a real that may use a Fortran `D`/`d` exponent and require it to be
/// finite.
pub(crate) fn parse_fortran_real(text: &str) -> Result<f64, FortranRealError> {
    let value = text
        .replace(['D', 'd'], "e")
        .parse::<f64>()
        .map_err(|_| FortranRealError::Invalid)?;
    if !value.is_finite() {
        return Err(FortranRealError::NonFinite);
    }
    Ok(value)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn plain_decimal_grammar() {
        for ok in ["1", "-1", "+1.", ".5", "1.5e3", "1E-3", "0.0"] {
            assert!(is_plain_decimal(ok), "{ok}");
        }
        for bad in [
            "", "+", ".", "1e", "1e+", "1D3", "inf", "nan", "1.2.3", " 1", "0x1",
        ] {
            assert!(!is_plain_decimal(bad), "{bad}");
        }
    }

    #[test]
    fn underflow_detection() {
        assert!(underflowed_to_zero("1e-999", 0.0));
        assert!(underflowed_to_zero("1D-999", 0.0));
        assert!(!underflowed_to_zero("0.000", 0.0));
        assert!(!underflowed_to_zero("0e5", 0.0));
        assert!(!underflowed_to_zero("1e-3", 1e-3));
    }

    #[test]
    fn fortran_float_preserves_accepted_values_and_errors() {
        for token in [
            "1D2", "-4.5d-3", "0", "-0.0", "inf", "-inf", "NaN", "1d999", "1d-999", "", "1D", " 1",
        ] {
            let expected = token.replace(['D', 'd'], "E").parse::<f64>();
            match (parse_fortran_float(token), expected) {
                (Ok(actual), Ok(expected)) if actual.is_nan() && expected.is_nan() => {}
                (Ok(actual), Ok(expected)) => {
                    assert_eq!(actual.to_bits(), expected.to_bits(), "{token}")
                }
                (Err(actual), Err(expected)) => {
                    assert_eq!(actual.to_string(), expected.to_string(), "{token}")
                }
                pair => panic!("mismatched result for {token:?}: {pair:?}"),
            }
        }
    }

    #[test]
    fn fortran_real() {
        assert_eq!(parse_fortran_real("1.5D2"), Ok(150.0));
        assert_eq!(parse_fortran_real("x"), Err(FortranRealError::Invalid));
        assert_eq!(
            parse_fortran_real("1D999"),
            Err(FortranRealError::NonFinite)
        );
        assert_eq!(parse_fortran_real("inf"), Err(FortranRealError::NonFinite));
    }
}
