//! Without the instrumentation feature the canonical-search counters stay zero.
use chematic_smiles::{CanonicalSearchStats, reset_search_stats, search_stats_snapshot};

#[test]
fn search_stats_are_zero_without_instrumentation() {
    reset_search_stats();
    let _ = chematic_smiles::canonical_smiles(&chematic_smiles::parse("c1ccccc1O").unwrap());
    if !cfg!(feature = "canonical-search-instrumentation") {
        assert_eq!(search_stats_snapshot(), CanonicalSearchStats::default());
    }
}
