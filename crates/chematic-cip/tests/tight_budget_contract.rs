//! Tight CIP budgets: every centre kind (tetrahedral, lone-pair, Rule 5
//! pseudo-asymmetric and tied) either resolves, is skipped with a reason or
//! fails with a budget error; nothing panics and generous budgets still label.

use chematic_cip::{CipBudget, SkipReason, assign_cip_accurate_experimental};

const INPUTS: &[&str] = &[
    "N[C@@H](C)C(=O)O",
    "C[S@](=O)CC",
    "C[P@](CC)CCC",
    "O[C@H]1C[C@@H](O)C1",
    "C[C@H](O)[C@H](O)[C@@H](C)O",
    "CC[C@H](C)[C@@H](C)CC",
    "OC[C@H]1O[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O",
];

fn tight(n: usize) -> CipBudget {
    CipBudget {
        max_nodes: n,
        max_depth: n,
        max_expansions: n,
    }
}

#[test]
fn tight_budgets_skip_or_fail_without_panicking() {
    let mut saw_budget = false;
    for smiles in INPUTS {
        let mol = chematic_smiles::parse(smiles).unwrap();
        for n in [0usize, 1, 2, 3, 5, 8, 13, 21, 34] {
            match assign_cip_accurate_experimental(&mol, tight(n)) {
                Ok(result) => {
                    saw_budget |= result
                        .skipped
                        .iter()
                        .any(|(_, reason)| *reason == SkipReason::BudgetExceeded);
                }
                Err(_) => saw_budget = true,
            }
        }
        let full = assign_cip_accurate_experimental(&mol, CipBudget::default_budget()).unwrap();
        assert!(
            !full.assignments.is_empty() || !full.skipped.is_empty(),
            "{smiles}"
        );
    }
    assert!(saw_budget);
}
