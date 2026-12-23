//! All chematic-cip integration tests in one binary, so the crate and its
//! dependencies are linked once instead of once per file.

#[path = "auxiliary_lone_pair.rs"]
mod auxiliary_lone_pair;
#[path = "centre_subset_assignment.rs"]
mod centre_subset_assignment;
mod common;
#[path = "compare_digraph_error_display_contract.rs"]
mod compare_digraph_error_display_contract;
#[path = "corpus_report.rs"]
mod corpus_report;
#[path = "corpus_smoke.rs"]
mod corpus_smoke;
#[path = "kekule_s0_stereo_invariance.rs"]
mod kekule_s0_stereo_invariance;
#[path = "mancude_context.rs"]
mod mancude_context;
#[path = "mancude_corpus_classification.rs"]
mod mancude_corpus_classification;
#[path = "mancude_decision_regression.rs"]
mod mancude_decision_regression;
#[path = "mancude_digraph_diff.rs"]
mod mancude_digraph_diff;
#[path = "missing_stereo_order_contract.rs"]
mod missing_stereo_order_contract;
#[path = "rational_order_contract.rs"]
mod rational_order_contract;
#[path = "rule4b_production_parity.rs"]
mod rule4b_production_parity;
#[path = "tight_budget_contract.rs"]
mod tight_budget_contract;
#[path = "uncharacterized_diagnosis.rs"]
mod uncharacterized_diagnosis;
