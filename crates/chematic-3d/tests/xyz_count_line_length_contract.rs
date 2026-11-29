use chematic_3d::{XyzError, XyzParseLimits, parse_xyz_with_limits};

#[test]
fn overlong_count_line_is_refused() {
    let limits = XyzParseLimits {
        max_line_bytes: 4,
        ..Default::default()
    };
    let input = "1          \ncomment\nC 0 0 0\n";
    assert!(matches!(
        parse_xyz_with_limits(input, limits),
        Err(XyzError::LineTooLong { line: 1, limit: 4 })
    ));
}
