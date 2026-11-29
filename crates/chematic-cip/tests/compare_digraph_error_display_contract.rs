//! A digraph budget failure surfaced during comparison keeps its message.
use chematic_cip::{CipCompareError, CipError};

#[test]
fn wrapped_digraph_error_display_includes_the_budget_reason() {
    let error = CipCompareError::Digraph(CipError::BudgetExceeded {
        reason: "node limit".into(),
    });
    assert_eq!(
        error.to_string(),
        "digraph error: CIP digraph budget exceeded: node limit"
    );
}
