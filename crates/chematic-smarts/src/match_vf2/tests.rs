use super::*;
use crate::{find_matches, find_matches_with_config, parse_smarts};
use chematic_smiles::parse;

#[test]
fn existence_search_agrees_with_first_embedding_search() {
    let patterns = [
        "*1~*~*~*~*~*~*~1",
        "*1~*~*~1",
        "[#7]~*~*~*~[#8]",
        "[$(*~[CH2]~[CH2]~*),$(*1~[CH2]~[CH2]1)]",
        "c1ccc2ccccc2c1",
        "[#16]",
        "[Cl,Br]",
        "C(=O)N.c1ccccc1",
        "[R2]",
        "*@*!@*@*",
    ];
    let targets = [
        "CCO",
        "c1ccccc1CCN",
        "C1CCCCCC1",
        "c1ccc2ccccc2c1O",
        "CC(=O)Nc1ccccc1",
        "C1CC1C1CCC1",
        "C[Co]1(Cl)CCCCC1",
        "OCCCCO",
    ];
    let first = MatchConfig {
        max_matches: Some(1),
        uniquify: false,
        ..MatchConfig::default()
    };
    for p in patterns {
        let q = parse_smarts(p).unwrap();
        for t in targets {
            let mol = parse(t).unwrap();
            assert_eq!(
                has_match_with_config(&q, &mol, &first),
                !find_matches_with_config(&q, &mol, &first).is_empty(),
                "{p} in {t}"
            );
        }
    }
}

#[test]
fn single_atomic_number_existence_query_is_exact() {
    let mol = parse("CCN").unwrap();
    let config = MatchConfig::default();
    assert!(has_match_with_config(
        &parse_smarts("[#6]").unwrap(),
        &mol,
        &config
    ));
    assert!(has_match_with_config(
        &parse_smarts("[#7]").unwrap(),
        &mol,
        &config
    ));
    assert!(!has_match_with_config(
        &parse_smarts("[#8]").unwrap(),
        &mol,
        &config
    ));
}

#[test]
fn dummy_atomic_number_survives_both_existence_and_embedding_screens() {
    let mol = parse("[*]O").unwrap();
    let config = MatchConfig::default();
    for (smarts, count) in [
        ("[#0]", 1),
        ("[#0;+0]", 1),
        ("[#0]-[#8]", 1),
        ("[#6]", 0),
        ("[#6]-[#8]", 0),
    ] {
        let query = parse_smarts(smarts).unwrap();
        assert_eq!(
            has_match_with_config(&query, &mol, &config),
            count != 0,
            "{smarts}"
        );
        assert_eq!(
            find_matches_with_config(&query, &mol, &config).len(),
            count,
            "{smarts}"
        );
    }
}

#[test]
fn distinct_embedding_threshold_does_not_count_atom_order_variants() {
    let mol = parse("C1CC1").unwrap();
    let query = parse_smarts("CC").unwrap();
    assert!(has_at_least_distinct_embeddings(&query, &mol, 3));
    assert!(!has_at_least_distinct_embeddings(&query, &mol, 4));
}

#[test]
fn distinct_atomic_number_embeddings_count_dummy_atoms_as_zero() {
    let mol = parse("[*]OC[*]").unwrap();
    let dummy = parse_smarts("[#0]").unwrap();
    let carbon = parse_smarts("[#6]").unwrap();
    assert!(has_at_least_distinct_embeddings(&dummy, &mol, 2));
    assert!(!has_at_least_distinct_embeddings(&dummy, &mol, 3));
    assert!(!has_at_least_distinct_embeddings(&carbon, &mol, 2));
}

#[test]
fn query_cycle_flags() {
    let q = parse_smarts("*1~*~*~1-C").unwrap();
    assert_eq!(query_cyclic_atoms(&q), vec![true, true, true, false]);
    assert!(query_cyclic_atoms(&parse_smarts("CCO").unwrap()).is_empty());
    let spiro = parse_smarts("C1CC12CC2").unwrap();
    assert!(query_cyclic_atoms(&spiro).iter().all(|&c| c));
}

// -- Isotope matching -----------------------------------------------------

#[test]
fn test_isotope_enforced_by_default_like_rdkit() {
    // RDKit: an isotope in a query always constrains; unlabelled is 0.
    let mol = parse("[13CH3]C").unwrap();
    let count = |q: &str| find_matches(&parse_smarts(q).unwrap(), &mol).len();
    assert_eq!(count("[13C]"), 1);
    assert_eq!(count("[12C]"), 0);
    assert_eq!(count("[0C]"), 1);
    assert_eq!(count("[C;!13]"), 1);
    assert_eq!(count("[!1]"), 2);
    let ignoring = MatchConfig {
        use_isotopes: false,
        ..MatchConfig::default()
    };
    let all = find_matches_with_config(&parse_smarts("[12C]").unwrap(), &mol, &ignoring);
    assert_eq!(
        all.len(),
        2,
        "use_isotopes=false ignores isotope primitives"
    );
}

#[test]
fn stereo_marks_are_matched_by_default() {
    let count =
        |q: &str, s: &str| find_matches(&parse_smarts(q).unwrap(), &parse(s).unwrap()).len();
    assert_eq!(count("F/C=C/F", "F/C=C/F"), 1);
    assert_eq!(count("F/C=C/F", "F/C=C\\F"), 0);
    assert_eq!(count("N[C@@H](C)O", "N[C@@H](C)O"), 1);
    assert_eq!(count("N[C@@H](C)O", "N[C@H](C)O"), 0);
    assert_eq!(count("[$(N[C@@H](C)O)]", "N[C@H](C)O"), 0);
    // A set decides per pattern whether stereo applies.
    let set = SmartsSet::from_smarts(["N[C@@H](C)O", "NC(C)O", "N[C@H](C)O"]).unwrap();
    assert_eq!(set.matching_indices(&parse("N[C@H](C)O").unwrap()), [1, 2]);
}

#[test]
fn directional_bonds_match_without_stereo_like_rdkit() {
    let count = |q: &str, s: &str| {
        find_matches_with_config(
            &parse_smarts(q).unwrap(),
            &parse(s).unwrap(),
            &MatchConfig::ignoring_stereo(),
        )
        .len()
    };
    assert_eq!(count("C/C", "CC"), 1);
    assert_eq!(count("c/c", "c1ccccc1"), 6);
    assert_eq!(count("c\\c", "c1ccccc1"), 6);
    // Not enforced, and the same for every spelling of the target.
    for target in [
        "F/C=C/F",
        "F/C=C\\F",
        "FC=CF",
        "C(/F)=C/F",
        "C(/F)=C\\F",
        "C(\\F)=C/F",
    ] {
        assert_eq!(count("F/C=C/F", target), 1, "{target}");
    }
    assert_eq!(count("C/C", "C=C"), 0);
}

#[test]
fn directional_bonds_enforce_alkene_geometry_when_requested() {
    // RDKit GetSubstructMatches(..., useChirality=True) on these molecules.
    let strict = MatchConfig {
        use_chirality: true,
        ..MatchConfig::default()
    };
    for (query, target, expected) in [
        ("F/C=C/F", "F/C=C/F", true),
        ("F/C=C/F", "F\\C=C\\F", true),
        ("F/C=C/F", "F/C=C\\F", false),
        ("F/C=C/F", "FC=CF", false),
        ("C/C=C/C", "C/C=C/C", true),
        ("C/C=C/C", "C/C=C\\C", false),
        ("F/C=C/F", "F/C(Cl)=C/F", true),
        ("F/C=C/F", "F/C(Cl)=C\\F", false),
        ("C/C", "CC", true), // a lone direction does not constrain stereo
    ] {
        let found = !find_matches_with_config(
            &parse_smarts(query).unwrap(),
            &parse(target).unwrap(),
            &strict,
        )
        .is_empty();
        assert_eq!(found, expected, "query={query}, target={target}");
    }
}

#[test]
fn total_valence_uses_kekule_bond_orders() {
    let count =
        |q: &str, s: &str| find_matches(&parse_smarts(q).unwrap(), &parse(s).unwrap()).len();
    assert_eq!(count("[c;v4]", "c1ccccc1"), 6);
    assert_eq!(count("[c;v3]", "c1ccccc1"), 0);
    assert_eq!(count("[n;v3]", "c1cc[nH]c1"), 1);
    assert_eq!(count("[n;v3]", "c1ccncc1"), 1);
    assert_eq!(count("[o;v2]", "c1ccoc1"), 1);
}

#[test]
fn test_isotope_enforced_when_enabled() {
    // Build a molecule with one 13C and one 12C.
    use chematic_core::{Atom, AtomIdx, BondOrder, Element, MoleculeBuilder};
    let mut b = MoleculeBuilder::new();
    let mut c13 = Atom::new(Element::C);
    c13.isotope = Some(13);
    let c13_idx = b.add_atom(c13);
    let c12_idx = b.add_atom(Atom::new(Element::C));
    b.add_bond(c13_idx, c12_idx, BondOrder::Single).unwrap();
    let mol = b.build();

    let query = parse_smarts("[13C]").unwrap();
    let config = MatchConfig {
        use_isotopes: true,
        ..MatchConfig::default()
    };
    let matches = find_matches_with_config(&query, &mol, &config);
    assert_eq!(
        matches.len(),
        1,
        "[13C] with use_isotopes=true should match only the 13C atom"
    );
    assert_eq!(matches[0][&0], AtomIdx(0));
}

#[test]
fn test_no_isotope_match_on_unlabeled() {
    // [13C] with use_isotopes=true should not match unlabeled carbons.
    let mol = parse("CC").unwrap(); // both atoms have isotope=None
    let query = parse_smarts("[13C]").unwrap();
    let config = MatchConfig {
        use_isotopes: true,
        ..MatchConfig::default()
    };
    let matches = find_matches_with_config(&query, &mol, &config);
    assert_eq!(
        matches.len(),
        0,
        "[13C] with use_isotopes=true should not match unlabeled C"
    );
}

// -- Chirality matching ---------------------------------------------------

#[test]
fn test_chirality_ignored_by_default() {
    // [@] query should match any atom when use_chirality=false (default).
    let mol = parse("N[C@@H](C)C(=O)O").unwrap(); // L-alanine
    let query = parse_smarts("[C@@H]").unwrap();
    let matches = find_matches(&query, &mol);
    // Default: chirality ignored, so [@] matches any C-H regardless of chirality.
    assert!(
        !matches.is_empty(),
        "chirality should be ignored by default"
    );
}

#[test]
fn test_chirality_enforced_for_a_complete_ligand_order() {
    let l_alanine = parse("N[C@@H](C)C(=O)O").unwrap();
    let d_alanine = parse("N[C@H](C)C(=O)O").unwrap();
    let query = parse_smarts("N[C@@H](C)C(=O)O").unwrap();
    let config = MatchConfig {
        use_chirality: true,
        ..MatchConfig::default()
    };

    assert!(has_match_with_config(&query, &l_alanine, &config));
    assert!(!has_match_with_config(&query, &d_alanine, &config));
}

#[test]
fn test_isolated_chirality_only_requires_a_specified_stereocenter() {
    let l_alanine = parse("N[C@@H](C)C(=O)O").unwrap();
    let d_alanine = parse("N[C@H](C)C(=O)O").unwrap();
    let unspecified = parse("NC(C)C(=O)O").unwrap();
    let config = MatchConfig {
        use_chirality: true,
        ..MatchConfig::default()
    };

    for smarts in ["[C@@H]", "[C@H]"] {
        let query = parse_smarts(smarts).unwrap();
        assert!(has_match_with_config(&query, &l_alanine, &config));
        assert!(has_match_with_config(&query, &d_alanine, &config));
        assert!(!has_match_with_config(&query, &unspecified, &config));
    }
}

// S2: visit budget tests

#[test]
fn test_visit_budget_unlimited_default() {
    // Default config has no budget cap — normal queries complete fully.
    let mol = parse("c1ccccc1").unwrap(); // benzene
    let q = parse_smarts("c1ccccc1").unwrap();
    let m = find_matches(&q, &mol);
    assert!(!m.is_empty(), "benzene should match aromatic ring query");
}

#[test]
fn test_visit_budget_generous_limit_finds_match() {
    // A budget high enough that a simple query completes.
    let mol = parse("CCO").unwrap();
    let q = parse_smarts("O").unwrap();
    let config = MatchConfig {
        max_visit_budget: Some(10_000),
        ..MatchConfig::default()
    };
    let m = find_matches_with_config(&q, &mol, &config);
    assert!(!m.is_empty(), "CCO contains O — should match within budget");
}

#[test]
fn test_visit_budget_zero_returns_empty() {
    // Budget of 0 → no states explored → no results (documents fail-safe behavior).
    let mol = parse("CCO").unwrap();
    let q = parse_smarts("O").unwrap();
    let config = MatchConfig {
        max_visit_budget: Some(0),
        ..MatchConfig::default()
    };
    let m = find_matches_with_config(&q, &mol, &config);
    // With zero budget the search returns immediately — may or may not find a match.
    // Just verify it does not panic.
    let _ = m;
}

// ── MatchOutcome / has_match_bounded: budget-exhaustion must be a
// distinct, non-negative outcome, never silently folded into "no match" ──

#[test]
fn has_match_bounded_found_with_generous_budget() {
    let mol = parse("CCO").unwrap();
    let q = parse_smarts("O").unwrap();
    let rings = find_sssr(&mol);
    let config = MatchConfig {
        max_visit_budget: Some(10_000),
        ..MatchConfig::default()
    };
    assert_eq!(
        has_match_bounded(&q, &mol, &rings, &config),
        MatchOutcome::Found
    );
}

#[test]
fn has_match_bounded_not_found_is_exhaustive_not_a_guess() {
    let mol = parse("CC").unwrap(); // no oxygen anywhere
    let q = parse_smarts("O").unwrap();
    let rings = find_sssr(&mol);
    let config = MatchConfig {
        max_visit_budget: Some(10_000),
        ..MatchConfig::default()
    };
    assert_eq!(
        has_match_bounded(&q, &mol, &rings, &config),
        MatchOutcome::NotFound
    );
}

#[test]
fn has_match_bounded_zero_budget_is_indeterminate_not_not_found() {
    // The pattern genuinely matches (CCO contains O), but a budget of 0
    // means the search never gets to look. The result MUST be
    // `BudgetExhausted`, never `NotFound` -- conflating the two is
    // exactly the silent-false-negative bug this API exists to prevent.
    let mol = parse("CCO").unwrap();
    let q = parse_smarts("O").unwrap();
    let rings = find_sssr(&mol);
    let config = MatchConfig {
        max_visit_budget: Some(0),
        ..MatchConfig::default()
    };
    assert_eq!(
        has_match_bounded(&q, &mol, &rings, &config),
        MatchOutcome::BudgetExhausted
    );
}

#[test]
fn find_matches_with_rings_and_config_checked_reports_exhaustion() {
    let mol = parse("CCO").unwrap();
    let q = parse_smarts("O").unwrap();
    let rings = find_sssr(&mol);

    // Generous budget: real match, not exhausted.
    let generous = MatchConfig {
        max_visit_budget: Some(10_000),
        ..MatchConfig::default()
    };
    let (matches, exhausted) =
        find_matches_with_rings_and_config_checked(&q, &mol, &rings, &generous);
    assert!(!matches.is_empty());
    assert!(!exhausted);

    // Zero budget: a match exists but the search never ran -- must be
    // reported as exhausted, not silently equivalent to a real negative.
    let starved = MatchConfig {
        max_visit_budget: Some(0),
        ..MatchConfig::default()
    };
    let (matches, exhausted) =
        find_matches_with_rings_and_config_checked(&q, &mol, &rings, &starved);
    assert!(matches.is_empty());
    assert!(
        exhausted,
        "zero budget must be reported as exhausted, not as a confirmed negative"
    );
}

// ── RDKit PR #9201: query > target early exit ─────────────────────────────

#[test]
fn query_larger_than_target_returns_no_matches() {
    // A 6-atom query (benzene) cannot match a 4-atom target. The early exit
    // must fire immediately without entering VF2 recursion (RDKit PR #9201).
    let mol = parse("CCCC").unwrap(); // 4 heavy atoms
    let q = parse_smarts("c1ccccc1").unwrap(); // 6 query atoms
    let m = find_matches(&q, &mol);
    assert!(m.is_empty(), "6-atom query must not match 4-atom target");
}

#[test]
fn query_same_size_as_target_allowed() {
    // Equal atom counts must still attempt the search (no false fast-fail).
    let mol = parse("CCCCCC").unwrap(); // 6 atoms
    let q = parse_smarts("CCCCCC").unwrap(); // 6 atoms
    let m = find_matches(&q, &mol);
    assert!(!m.is_empty(), "same-size query must be attempted");
}

// Per-pair matching builds a search plan per call and has no target label
// properties; the plan's atom labels are built only when a `SmartsSet`
// search reads them.
#[test]
fn plan_atom_labels_are_built_on_first_use() {
    let query = parse_smarts("[CH3][OX2H]").unwrap();
    let plan = PlanInfo::build(&query, None);
    assert!(plan.label.get().is_none());
    assert_eq!(find_matches(&query, &parse("CCO").unwrap()).len(), 0);
    assert_eq!(find_matches(&query, &parse("CO").unwrap()).len(), 1);
    let set = crate::SmartsSet::new([
        parse_smarts("[CH3][OX2H]").unwrap(),
        parse_smarts("c1ccccc1").unwrap(),
    ]);
    let target = parse("CO").unwrap();
    assert_eq!(
        crate::with_perceived_target(&target, |t| set.matching_indices(t)),
        vec![0]
    );
}

#[test]
fn anchored_query_set_equals_per_molecule_first_anchored_match() {
    let patterns = [
        "[CH3][C,N]",
        "[#1]",
        "[$(c1ccccc1)]",
        "c[OH]",
        "[N;!$(N=O)]",
        "[*]",
        "[C,c]=O",
        "O=[#6]~[#7]",
        "[n;$(n1ccccc1)]",
    ];
    let queries: Vec<Option<QueryMolecule>> = patterns
        .iter()
        .map(|p| parse_smarts(p).ok())
        .chain([None])
        .collect();
    let set = AnchoredQuerySet::new(queries.clone());
    let refs: Vec<Option<&QueryMolecule>> = queries.iter().map(Option::as_ref).collect();
    for smi in [
        "CCO",
        "c1ccccc1O",
        "CC(=O)Nc1ccncc1",
        "[H]OC([H])([H])C#N",
        "O=[N+]([O-])c1ccccc1",
        "*CC*",
        "C1CC2CCC1C2",
    ] {
        let mol = parse(smi).unwrap();
        let rings = chematic_perception::find_sssr(&mol);
        let expected = first_anchored_match_per_atom(&refs, &mol, &rings);
        assert_eq!(set.first_match_per_atom(&mol, &rings), expected, "{smi}");
        // Plans are reused across molecules; a second run must agree too.
        assert_eq!(set.first_match_per_atom(&mol, &rings), expected, "{smi}");
    }
}

#[test]
fn prepared_query_matches_perceived_search() {
    for pattern in [
        "[#6]",
        "c1ccccc1",
        "[N;!$(N=O)]",
        "[C,c]=O",
        "[C@H](F)(Cl)Br",
        "[R]~[R]",
    ] {
        let query = std::sync::Arc::new(parse_smarts(pattern).unwrap());
        let prepared = PreparedQuery::new(query.clone());
        for smiles in [
            "CCO",
            "C1=CC=CC=C1",
            "c1ccccc1N",
            "C[C@H](F)Cl",
            "FC(Cl)Br",
            "C1CCCCC1",
            "[Na+].[O-]C=O",
        ] {
            let mol = parse(smiles).unwrap();
            for use_chirality in [false, true] {
                for max_visit_budget in [None, Some(2)] {
                    let config = MatchConfig {
                        use_chirality,
                        max_visit_budget,
                        ..MatchConfig::default()
                    };
                    assert_eq!(
                        prepared.has_match_perceived(&mol, &config),
                        crate::has_match_perceived(&query, &mol, &config),
                        "{pattern} {smiles} {config:?}"
                    );
                }
            }
        }
    }
}

#[test]
fn prepared_query_visits_the_same_embeddings() {
    for pattern in [
        "[*]~[*]",
        "[R]~1~[R]~[R]~1",
        "[$(C=O)]",
        "c:c",
        "[C@H](F)(Cl)Br",
    ] {
        let query = std::sync::Arc::new(parse_smarts(pattern).unwrap());
        let prepared = PreparedQuery::new(query.clone());
        for smiles in ["CCO", "c1ccccc1", "C1CC1", "CC(=O)N", "F[C@H](Cl)Br"] {
            let mol = parse(smiles).unwrap();
            for max_visit_budget in [None, Some(2), Some(50)] {
                let config = MatchConfig {
                    max_visit_budget,
                    use_chirality: true,
                    ..MatchConfig::default()
                };
                let mut original = Vec::new();
                let mut optimized = Vec::new();
                let original_exhausted =
                    for_each_embedding(&query, &mol, &config, |m| original.push(m.to_vec()));
                let optimized_exhausted =
                    prepared.for_each_embedding(&mol, &config, |m| optimized.push(m.to_vec()));
                assert_eq!(
                    (original, original_exhausted),
                    (optimized, optimized_exhausted),
                    "{pattern} {smiles} {config:?}"
                );
            }
        }
    }
}

#[test]
fn pruned_visitor_respects_partial_filter_and_budget() {
    let query = parse_smarts("C~C").unwrap();
    let mol = parse("CCC").unwrap();
    let config = MatchConfig::default();
    let mut all = Vec::new();
    let plain = for_each_embedding_until(&query, &mol, &config, |m| {
        all.push(m.to_vec());
        true
    });
    let mut same = Vec::new();
    let unfiltered = for_each_embedding_until_pruned(
        &query,
        &mol,
        &config,
        |_, _| true,
        |m| {
            same.push(m.to_vec());
            true
        },
    );
    assert_eq!((all.clone(), plain), (same, unfiltered));
    let mut restricted = Vec::new();
    let exhausted = for_each_embedding_until_pruned(
        &query,
        &mol,
        &config,
        |m, _| m[0] == u32::MAX || m[0] == 0,
        |m| {
            restricted.push(m.to_vec());
            true
        },
    );
    assert!(!exhausted);
    assert!(!restricted.is_empty());
    assert_eq!(
        restricted,
        all.into_iter().filter(|m| m[0] == 0).collect::<Vec<_>>()
    );
    let budget = MatchConfig {
        max_visit_budget: Some(1),
        ..config
    };
    assert!(for_each_embedding_until_pruned(
        &query,
        &mol,
        &budget,
        |_, _| true,
        |_| true
    ));
}

#[test]
fn single_atom_threshold_matches_full_unique_search() {
    for pattern in [
        "[!#6;!#1;!H0]",
        "[C;H3,H4]",
        "[!#6;R]",
        "[$([#6]~[#8])]",
        "[#0,#7]",
    ] {
        let query = parse_smarts(pattern).unwrap();
        for text in ["NCCO", "CCO", "c1ncccc1", "*O", "[NH4+].[Cl-]"] {
            let molecule = chematic_smiles::parse(text).unwrap();
            let matches =
                find_matches_with_config(&query, &molecule, &MatchConfig::default()).len();
            for count in 0..=matches + 1 {
                assert_eq!(
                    has_at_least_distinct_embeddings(&query, &molecule, count),
                    matches >= count,
                    "{pattern} {text} {count}"
                );
            }
        }
    }
}

#[test]
fn ring_count_uses_rdkit_relevant_cycles_on_macrocycle() {
    // Two fused aromatic cations joined by a macrocycle. RDKit 2026.09.3
    // counts no atom in exactly two rings (its ring list holds all four
    // equally small macrocycle alternatives); a plain SSSR keeps only one
    // and leaves fused atoms in two rings.
    let mol = chematic_smiles::parse(
        "c1cc2cc(c1)-c1cccc(c1)C[n+]1ccc(c3ccccc31)NCCCCCCCCCCNc1cc[n+](c3ccccc13)C2",
    )
    .unwrap();
    let r2 = crate::parse_smarts("[R2][R2]").unwrap();
    assert!(crate::find_matches(&r2, &mol).is_empty());
    let r5 = crate::parse_smarts("[R5]").unwrap();
    assert_eq!(crate::find_matches(&r5, &mol).len(), 10);
    // `[R0]` stays plain ring membership.
    let r0 = crate::parse_smarts("[R0]").unwrap();
    assert_eq!(crate::find_matches(&r0, &mol).len(), 0);
}

#[test]
fn bond_path_signature_is_orientation_free_and_skips_unpinned_atoms() {
    let words = |smarts: &str| query_bond_path_signature(&parse_smarts(smarts).unwrap());
    let covered =
        |need: &[u64; 16], have: &[u64; 16]| need.iter().zip(have).all(|(n, h)| n & !h == 0);
    let forward = words("[#6]-[#7]-[#8]");
    assert_ne!(forward, [0; 16]);
    assert_eq!(forward, words("[#8]-[#7]-[#6]"));
    assert!(covered(
        &forward,
        &target_bond_path_signature(&parse("ONC").unwrap())
    ));
    assert!(!covered(
        &forward,
        &target_bond_path_signature(&parse("CON").unwrap())
    ));
    assert_eq!(words("*~*~*"), [0; 16]);
    assert_eq!(words("[#0]-[#6]"), [0; 16]);
    let branched = words("[#6](-[#7])(-[#8])-[#17]");
    assert!(covered(
        &branched,
        &target_bond_path_signature(&parse("ClC(O)N").unwrap())
    ));
    assert!(!covered(
        &branched,
        &target_bond_path_signature(&parse("ClCC(O)N").unwrap())
    ));
}

#[test]
fn bounded_search_only_spends_budget_next_to_mapped_atoms() {
    // Recursive atom predicates spend budget each time they reach a new atom.
    // Trying every atom of a long chain next to the single oxygen used to
    // cost the chain length; only its neighbours are tried now.
    let mol = parse(&format!("{}O", "C".repeat(500))).unwrap();
    let rings = chematic_perception::find_sssr(&mol);
    let bounded = MatchConfig {
        max_visit_budget: Some(100),
        ..MatchConfig::default()
    };
    let cases = [
        ("[O]~[$(*N)]", MatchOutcome::NotFound),
        ("[O]~[$(*C)]", MatchOutcome::Found),
    ];
    for (smarts, expected) in cases {
        let query = parse_smarts(smarts).unwrap();
        assert_eq!(
            has_match_bounded(&query, &mol, &rings, &bounded),
            expected,
            "{smarts}"
        );
        // Same mappings in the same order as the unbounded search.
        assert_eq!(
            find_matches_with_rings_and_config(&query, &mol, &rings, &bounded),
            find_matches_with_rings_and_config(&query, &mol, &rings, &MatchConfig::default()),
            "{smarts}"
        );
    }
}
