#[test]
#[ignore = "slow real-budget VF2 calibration (~200ms release / ~3-5s debug \
            in isolation, but a real-budget VF2 search is a poor fit for \
            the default suite under concurrent CI load) -- run explicitly \
            with `cargo test -p chematic-chem --test all drug_score_pathological:: -- --ignored \
            drug_score_pathological_macrocycle_does_not_hang`. The \
            underlying budget-exhaustion-folds-to-flagged mechanism this \
            test exercises has a fast, deterministic default-suite test \
            in alerts.rs \
            (checked_matches_zero_budget_is_deterministic_budget_exhausted)."]
fn drug_score_pathological_macrocycle_does_not_hang() {
    // Regression test for the exact repro molecule from PR #137's descriptor
    // census RFC (`docs/rfcs/descriptor_census_rfc.md` on `diag/descriptor-census`):
    // a symmetric bis-isoquinolinium macrocycle that, before this fix, drove
    // `drug_score` -> `alerts::pains_matches` -> `match_vf2::match_recursive`
    // into a multi-minute VF2 combinatorial blowup (confirmed via a stack
    // sampler showing zero forward progress ~15 recursion levels deep).
    //
    // The fix adds a hard VF2 visit-budget cap (`MatchConfig::max_visit_budget`)
    // to every PAINS/Brenk match site in `alerts.rs`, on top of the existing
    // existence-only `max_matches: Some(1)` short-circuit — so a pathological
    // symmetric target fails fast instead of hanging. A budget cutoff is
    // never silently read as "no match": it resolves to
    // `MatchOutcome::BudgetExhausted`, which folds into `pains_matches`'s
    // output as if it *had* matched (fail-safe: flag when uncertain, never
    // silently clean — see `alerts::checked_matches`/`fold_conservative`).
    // This test has no per-test timeout mechanism to hook into (none exists
    // elsewhere in this suite), so it asserts wall-clock elapsed time
    // directly; 30s is generous slack over the ~200ms (release) / ~5s (debug)
    // observed locally, while still catching a regression back to "hangs".
    let m = chematic_smiles::parse(
        "C1=C\\c2ccc(cc2)C[n+]2ccc(c3ccccc32)NCCCCCCCCCCNc2cc[n+](c3ccccc23)Cc2ccc/1cc2",
    )
    .unwrap();
    let start = std::time::Instant::now();
    let score = chematic_chem::drug_score(&m);
    let elapsed = start.elapsed();
    assert!(score.is_finite(), "drug_score must return a finite value");
    assert!(
        elapsed < std::time::Duration::from_secs(30),
        "drug_score on the pathological macrocycle took {elapsed:?}, expected it to \
         fail fast within the VF2 visit budget"
    );
}
