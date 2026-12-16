//! Deadline and isotope-label edges of the MCS search.

use chematic_smarts::{
    McsAtomComparison, McsBondComparison, McsConfig, McsObjective,
    find_mcs_with_comparison_checked, find_mcs_with_config_checked,
};
use chematic_smiles::parse;

#[test]
fn expired_deadline_reports_timeout_before_searching() {
    let a = parse("c1ccccc1CCO").unwrap();
    let b = parse("c1ccccc1CCN").unwrap();
    let config = McsConfig {
        timeout_ms: Some(0),
        ..McsConfig::default()
    };
    let outcome = find_mcs_with_config_checked(&[&a, &b], &config);
    assert!(outcome.was_timed_out());
    assert_eq!(outcome.into_query().atom_count(), 0);
}

#[test]
fn deadline_during_search_reports_timeout_with_best_so_far() {
    // Two large, nearly symmetric graphs with any-atom/any-bond comparison:
    // the exhaustive search runs far past a 1 ms budget.
    let a = parse("C1CC2CCC3CCC4CCC5CCC6CCC7CCC8CCC9CCC1C9C8C7C6C5C4C3C2").unwrap();
    let b = parse("C1CC2CCC3CCC4CCC5CCC6CCC7CCC8CCC9CCCC1C9C8C7C6C5C4C3C2").unwrap();
    let config = McsConfig {
        timeout_ms: Some(1),
        max_search_nodes: None,
        ..McsConfig::default()
    };
    for objective in [McsObjective::AtomCount, McsObjective::BondCount] {
        let outcome = find_mcs_with_comparison_checked(
            &[&a, &b],
            &config,
            objective,
            McsAtomComparison::Any,
            McsBondComparison::Any,
        );
        assert!(outcome.was_timed_out());
    }
}

#[test]
fn isotope_labels_folding_to_one_class_still_compare_exactly() {
    // 1 and 257 share the folded 8-bit bound class but are different labels.
    let a = parse("[1CH4]").unwrap();
    let b = parse("[257CH4]").unwrap();
    let outcome = find_mcs_with_comparison_checked(
        &[&a, &b],
        &McsConfig::default(),
        McsObjective::AtomCount,
        McsAtomComparison::Isotopes,
        McsBondComparison::OrderExact,
    );
    assert!(!outcome.was_timed_out());
    assert_eq!(outcome.into_query().atom_count(), 0);
}

#[test]
fn unlimited_node_budget_completes_fused_ring_search() {
    let a = parse("C1CCC2CCCCC2C1").unwrap();
    let b = parse("C1CCC2CCCC2C1").unwrap();
    let config = McsConfig {
        max_search_nodes: None,
        ..McsConfig::default()
    };
    for objective in [McsObjective::AtomCount, McsObjective::BondCount] {
        let outcome = find_mcs_with_comparison_checked(
            &[&a, &b],
            &config,
            objective,
            McsAtomComparison::Elements,
            McsBondComparison::OrderExact,
        );
        assert!(!outcome.was_timed_out() && !outcome.was_resource_limited());
        assert_eq!(outcome.into_query().atom_count(), 9);
    }
}
