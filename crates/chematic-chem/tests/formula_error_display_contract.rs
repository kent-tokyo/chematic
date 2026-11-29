//! Formula parse errors render readable messages.
use chematic_chem::FormulaParseError;

#[test]
fn unbalanced_parentheses_render_a_message() {
    assert_eq!(
        FormulaParseError::UnbalancedParentheses.to_string(),
        "unbalanced parentheses in formula"
    );
}
