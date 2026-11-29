//! The relevant-cycle cap error names the exceeded cap.
use chematic_perception::RelevantCyclesTooMany;

#[test]
fn relevant_cycle_cap_error_names_the_cap() {
    assert_eq!(
        RelevantCyclesTooMany { cap: 7 }.to_string(),
        "more than 7 relevant cycles"
    );
}
