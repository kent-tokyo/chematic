use chematic_sds::{QuantityComparison::*, compare_quantities};

#[test]
fn unit_conversion_keeps_equal_values_equal() {
    for (a, au, b, bu) in [
        ("1.20", "g/cm³", "1200", "kg/m3"),
        ("25", "°C", "298.15", "K"),
        ("212", "℉", "100", "℃"),
        ("1", "atm", "101.325", "kPa"),
        ("1,013", "hPa", "101.3", "kPa"),
        ("5", "mPa·s", "5", "cP"),
        ("1.0", "mm²/s", "1", "cSt"),
        ("１．５", "％", "15000", "ppm"),
        (">= 10", "°C", "10以上", "℃"),
        ("10〜20", "g/L", "10 to 20", "kg/m^3"),
        ("約 3", "Pa", "~3", "Pa"),
        ("1.5×10^3", "Pa", "1.5", "kPa"),
    ] {
        assert_eq!(
            compare_quantities(a, au, b, bu),
            Equal,
            "{a} {au} / {b} {bu}"
        );
    }
}

#[test]
fn rounding_difference_and_undetermined_are_distinct() {
    assert_eq!(
        compare_quantities("1.2", "g/mL", "1240", "kg/m3"),
        EqualWithinRounding
    );
    assert_eq!(
        compare_quantities("1.20", "g/mL", "1240", "kg/m3"),
        Different
    );
    assert_eq!(compare_quantities("10", "°C", "12", "°C"), Different);
    assert_eq!(compare_quantities("<10", "°C", "10", "°C"), Different);
    assert_eq!(compare_quantities("<10", "°C", "<=10", "°C"), Different);
    for (a, au, b, bu) in [
        ("1.2", "g/cm3", "1.2", "Pa"),
        ("1", "wt%", "1", "vol%"),
        ("1,2", "g/cm3", "1.2", "g/cm3"),
        ("1.2 (20℃)", "g/cm3", "1.2", "g/cm3"),
        ("約1.2", "g/cm3", "1.2", "g/cm3"),
        ("1", "furlong", "1", "furlong"),
        ("20-10", "°C", "10", "°C"),
        ("20 - 10", "°C", "10", "°C"),
        ("データなし", "°C", "10", "°C"),
    ] {
        assert_eq!(
            compare_quantities(a, au, b, bu),
            Undetermined,
            "{a} {au} / {b} {bu}"
        );
    }
}
