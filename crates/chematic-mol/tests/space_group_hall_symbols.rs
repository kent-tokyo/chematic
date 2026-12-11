//! Hall-symbol parsing beyond the settings of the bundled table: rotations
//! about x and y, face-diagonal two-folds, S/T centring and refusals.

use chematic_mol::space_group::{
    SpaceGroupError, find_space_group, hall_symbol_operations, space_groups,
};

#[test]
fn every_table_setting_expands_to_its_order() {
    for group in space_groups() {
        let ops = group.operations();
        assert_eq!(ops.len(), group.order, "{}", group.hall);
        for op in &ops {
            assert!(!op.to_xyz().is_empty());
        }
        assert!(!group.xhm().is_empty());
    }
}

#[test]
fn rotations_about_x_and_y_and_diagonal_axes() {
    for symbol in [
        "P 4x", "P 6x", "P 3x", "P 3y", "P 4y", "P 6y", "P 2x 2'", "P 2y 2'", "P 2x 2\"",
        "P 2y 2\"", "S 1", "T 1", "-P 4x", "-P 6y", "P 41x", "P 31y", "R 3 -2\"",
    ] {
        let ops = hall_symbol_operations(symbol).unwrap_or_else(|e| panic!("{symbol}: {e}"));
        assert!(!ops.is_empty(), "{symbol}");
        let xyz: Vec<String> = ops.iter().map(|op| op.to_xyz()).collect();
        assert!(
            xyz.iter().all(|s| s.split(',').count() == 3),
            "{symbol}: {xyz:?}"
        );
    }
}

#[test]
fn malformed_hall_symbols_are_refused() {
    for symbol in [
        "P 2 2 2 2 2",
        "P 2 (1 2)",
        "P 2 (1 2 99)",
        "P 4'",
        "P 4 3'",
        "Q 2",
        "P 5",
        "P 2q",
        "P 3 3",
    ] {
        let error = hall_symbol_operations(symbol).unwrap_err();
        assert!(
            matches!(error, SpaceGroupError::InvalidHallSymbol { .. }),
            "{symbol}"
        );
        assert!(
            error.to_string().contains("invalid Hall symbol"),
            "{symbol}"
        );
    }
    let unknown = find_space_group("Q 9 9 9").unwrap_err();
    assert!(unknown.to_string().contains("unknown space group"));
}
