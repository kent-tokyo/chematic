//! MMFF errors that wrap an earlier stage show that stage's message.

use chematic_ff::rdkit_mmff::MmffPartialChargeError;
use chematic_ff::{MinimizerError, NumericTypeError};

#[test]
fn charge_calculation_failure_names_the_stage() {
    let err = MinimizerError::ChargeCalculation(NumericTypeError("no type 99".into()));
    let text = err.to_string();
    assert!(
        text.starts_with("MMFF94 charge calculation failed"),
        "{text}"
    );
    assert!(text.contains("no type 99"), "{text}");
}

#[test]
fn partial_charge_preparation_failure_shows_the_minimizer_error() {
    let inner = MinimizerError::TypeAssignment(NumericTypeError("no type 99".into()));
    let expected = inner.to_string();
    assert_eq!(
        MmffPartialChargeError::Preparation(inner).to_string(),
        expected
    );
}
