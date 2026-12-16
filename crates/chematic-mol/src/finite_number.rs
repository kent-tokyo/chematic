//! Finite numeric fields shared by format readers.

pub(crate) fn parse<E>(
    token: &str,
    line: usize,
    error: impl FnOnce(usize, String) -> E,
) -> Result<f64, E> {
    match token.parse::<f64>() {
        Ok(value) if value.is_finite() => Ok(value),
        _ => Err(error(line, format!("invalid number '{token}'"))),
    }
}

#[cfg(test)]
mod tests {
    use super::parse;

    #[test]
    fn finite_numbers_and_errors_preserve_input_and_line() {
        let error = |line, message| (line, message);
        assert_eq!(
            parse("-0.0", 3, error).unwrap().to_bits(),
            (-0.0_f64).to_bits()
        );
        assert_eq!(parse("1.25e2", 3, error), Ok(125.0));
        for token in ["NaN", "inf", "-inf", "1e999", "1D2", "", " 1"] {
            assert_eq!(
                parse(token, 7, error),
                Err((7, format!("invalid number '{token}'")))
            );
        }
    }
}
