//! Fixed-point text that reads back as the same `f64`.

/// `value` with at least `min` decimals and as many more as reading it back
/// to exactly `value` needs (Rust's shortest round-trip digits); `None` for
/// non-finite values.
pub(crate) fn exact_decimal(value: f64, min: usize) -> Option<String> {
    if !value.is_finite() {
        return None;
    }
    let shortest = format!("{value}");
    let decimals = shortest.split_once('.').map_or(0, |(_, d)| d.len());
    Some(format!("{value:.prec$}", prec = decimals.max(min)))
}

#[cfg(test)]
mod tests {
    use super::exact_decimal;

    #[test]
    fn shortest_exact_text() {
        assert_eq!(exact_decimal(1.5, 3).as_deref(), Some("1.500"));
        assert_eq!(exact_decimal(0.123456, 3).as_deref(), Some("0.123456"));
        assert_eq!(exact_decimal(-2.0, 0).as_deref(), Some("-2"));
        assert_eq!(exact_decimal(f64::NAN, 3), None);
        let third = 1.0 / 3.0;
        assert_eq!(
            exact_decimal(third, 3).unwrap().parse::<f64>().unwrap(),
            third
        );
    }
}
