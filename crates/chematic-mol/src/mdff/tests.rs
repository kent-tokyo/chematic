use super::*;

const WATER: &str = "1\nwater\n1 0 0\n0 1 0\n0 0 1\n1\nO\n1\nCartesian\nO 0 0 0\n";

#[test]
fn malformed_geometry_reports_which_field_is_invalid() {
    for (input, expected) in [
        ("".to_owned(), "missing atom count"),
        ("NaN\n".to_owned(), "invalid atom count"),
        ("0\n".to_owned(), "invalid atom count"),
        ("1\n".to_owned(), "missing title"),
        ("1\nwater\n".to_owned(), "missing cell vector"),
        ("1\nwater\n1 0\n".to_owned(), "invalid cell vector"),
        ("1\nwater\nX 0 0\n".to_owned(), "invalid cell vector"),
        (
            "1\nwater\n1 0 0\n0 1 0\n0 0 1\n".to_owned(),
            "missing type count",
        ),
        (WATER.replace("\n1\nO\n", "\nno\nO\n"), "invalid type count"),
        (WATER.replace("\n1\nO\n", "\n2\nO\n"), "invalid type count"),
        (
            WATER.replace("\nO\n1\n", "\nO H\n1\n"),
            "invalid type labels or counts",
        ),
        (
            WATER.replace("\nO\n1\n", "\nO\nzero\n"),
            "invalid atom type count",
        ),
        (
            WATER.replace("\nO\n1\n", "\nO\n0\n"),
            "invalid atom type count",
        ),
        (
            WATER.replace("O 0 0 0", "H 0 0 0"),
            "coordinate element mismatch",
        ),
        (
            WATER.replace("O 0 0 0", "O no 0 0"),
            "invalid atom position",
        ),
        (
            format!("{WATER}unexpected\n"),
            "unexpected trailing records",
        ),
    ] {
        assert!(
            parse_mdff(&input).unwrap_err().contains(expected),
            "{expected}: {input:?}"
        );
    }
}

#[test]
fn malformed_companion_and_invalid_record_are_rejected() {
    for (ions, expected) in [
        (
            "mass = 1\nmass = 2\n",
            "unknown or duplicate IONS.POT entry",
        ),
        ("mass = nope\n", "invalid IONS.POT numeric value"),
        ("O\nO\n", "duplicate IONS.POT labels"),
        ("mass = -1\n", "IONS.POT masses must be positive"),
    ] {
        assert!(
            parse_mdff_with_ions(WATER, Some(ions))
                .unwrap_err()
                .contains(expected),
            "{expected}"
        );
    }
    let mut record = parse_mdff(WATER).unwrap();
    record.title.push('\n');
    assert!(write_mdff(&record).unwrap_err().contains("invalid title"));
    record = parse_mdff(WATER).unwrap();
    record.types[0] = 0;
    assert!(
        write_mdff(&record)
            .unwrap_err()
            .contains("invalid atom type")
    );
    record = parse_mdff(WATER).unwrap();
    record.atoms[0].position[0] = f64::NAN;
    assert!(
        write_mdff(&record)
            .unwrap_err()
            .contains("invalid atom type or position")
    );
}
