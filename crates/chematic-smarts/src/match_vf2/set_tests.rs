use super::*;

#[test]
fn hetero_screens_keep_recursive_and_disjunctive_matches() {
    let patterns = [
        "[!#6;!#1;!H0]~*~[!#6;!#1;!H0]",
        "[#8,#6]~[!#6;!#1]",
        "[!#6;!#1]~[!#6;!#1]",
        "[!#6;!#1;!H0]",
        "[#0,#7]",
        "[F,Cl,Br,I]~*",
        "[#8;!#8]",
        "[#6,#7;!#1]",
        "[#8,#16]~[#6,#7]",
        "*@*!@*@*",
        "[R]",
        "[$([R]1@[R]@[R]1),$([#8])]",
        "[R,#6]",
        "[!R]",
        "[$([#8]~[CH2]~[CH2]),$([#7]~[CH2]~[CH2])]",
        "[$([#8]~[CH2]),$([#7]~[CH3])]",
        "[$([!#6;!#1;!H0]~[CH2]~[CH2])]",
    ];
    let queries: Vec<_> = patterns.iter().map(|p| parse_smarts(p).unwrap()).collect();
    let set = SmartsSet::new(queries.clone());
    for text in [
        "CCO",
        "ClCCBr",
        "C1CC1",
        "C1CCCCC1CC1CCCCC1",
        "N->[Cu]",
        "[Fe]C",
        "NCCO",
        "COC",
        "NCCN",
        "*O",
        "c1ccncc1",
        "[NH4+].[Cl-]",
    ] {
        let mol = chematic_smiles::parse(text).unwrap();
        let expected: Vec<_> = queries
            .iter()
            .enumerate()
            .filter_map(|(i, q)| {
                has_match_with_config(q, &mol, &MatchConfig::default()).then_some(i)
            })
            .collect();
        assert_eq!(set.matching_indices(&mol), expected, "{text}");
    }
}

fn assert_sync<T: Send + Sync>() {}

#[test]
fn set_is_send_and_sync() {
    assert_sync::<SmartsSet>();
}

const PATTERNS: &[&str] = &[
    "[OX2H]",
    "C(=O)[OH]",
    "c1ccccc1",
    "[N+](=O)[O-]",
    "[#6]",
    "[#7]",
    "[Cl,Br,I]",
    "[R2]",
    "[r5]",
    "[$(C=O)]-[#8]",
    "C-[C&H2&D2&+0]-O",
    "[c&H0&D3&+0]1:c:c:c:c:c:1",
    "*~*~*~*~*~*~*",
    "[#8]~*~*~*~[#8]",
    "[#7]~*~*~*~[#8]",
    "[!#6;!#1;!H0]~*~*~[!#6;!#1;!H0]",
    "[$([#8])]~*~[#7]",
    "[CH3]~*~*~*~[CH2]~*",
    "*~[CH2]~*~*~[CH3]",
    "[C@H](N)C(=O)O",
    "F-C(-F)-F",
    "[!#1]",
    "C.C",
    "[13C]",
    "c:n",
    "C#N",
];
const MOLS: &[&str] = &[
    "CC(=O)Oc1ccccc1C(=O)O",
    "N[C@@H](C)C(=O)O",
    "c1ccc2[nH]ccc2c1",
    "C1CC2CCC1C2",
    "[O-][N+](=O)c1ccc(Cl)cc1",
    "FC(F)(F)c1ccccn1",
    "[13CH4]",
    "CC#N",
    "O",
    "[Na+].[Cl-]",
    "C1CCC2(CC1)CCCC2",
    "OCCCCO",
    "CCCCCC",
    "CC1CCCCC1",
    "OCCN",
    "O.CCC.N",
    "N->[Cu]<-N",
];

#[test]
fn agrees_with_per_pattern_matching() {
    for config in [
        MatchConfig::default(),
        MatchConfig {
            use_chirality: true,
            ..MatchConfig::default()
        },
        MatchConfig {
            use_isotopes: false,
            ..MatchConfig::default()
        },
        MatchConfig {
            max_visit_budget: Some(10_000),
            ..MatchConfig::default()
        },
    ] {
        let set = SmartsSet::from_smarts(PATTERNS)
            .unwrap()
            .with_config(config.clone());
        for smi in MOLS {
            let mol = chematic_smiles::parse(smi).unwrap();
            let expected: Vec<usize> = (0..set.len())
                .filter(|&i| has_match_with_config(set.query(i).unwrap(), &mol, &config))
                .collect();
            assert_eq!(set.matching_indices(&mol), expected, "{smi} {config:?}");
            assert_eq!(set.any_match(&mol), !expected.is_empty());
            let (hits, stats) = set.matching_indices_with_stats(&mol);
            assert_eq!(hits, expected);
            assert!(stats.searched >= stats.matched && stats.searched <= stats.patterns);
        }
    }
}

#[test]
fn pair_screen_rejects_missing_bond_type() {
    // Ethanol has C, O and a C-O bond but no O-O bond.
    let set = SmartsSet::from_smarts(["OO", "CO", "C~O~C"]).unwrap();
    let mol = chematic_smiles::parse("CCO").unwrap();
    let (hits, stats) = set.matching_indices_with_stats(&mol);
    assert_eq!(hits, vec![1]);
    assert_eq!(stats.searched, 1);
}

#[test]
fn reports_bad_pattern_index() {
    let err = SmartsSet::from_smarts(["C", "C(", "N"]).unwrap_err();
    assert_eq!(err.index, 1);
}

/// Edge screens give the same answers through the dense label-pair table
/// (few labels) and the hashed fallback (too many labels for the table).
#[test]
fn dense_and_hashed_edge_screens_agree() {
    let small: Vec<String> = ["C-C", "C=O", "c:c", "C#N", "N~C", "C-,=O", "O-[#6]-[#7]"]
        .iter()
        .map(|s| s.to_string())
        .collect();
    let mut large = small.clone();
    for z in 1..=60 {
        large.push(format!("[#{z};+0]-[#6]"));
        large.push(format!("[#{z};-1]=[#8]"));
    }
    let targets = [
        "CC(=O)NCC#N",
        "c1ccccc1O",
        "C[O-].[Na+]",
        "FC(Cl)(Br)I",
        "O=C1CCCCN1",
        "[O-][N+](=O)c1ccccc1",
    ];
    for (patterns, dense) in [(&small, true), (&large, false)] {
        let queries: Vec<_> = patterns.iter().map(|p| parse_smarts(p).unwrap()).collect();
        let set = SmartsSet::new(queries.clone());
        assert_eq!(!set.index.edge_dense.is_empty(), dense);
        for text in targets {
            let mol = chematic_smiles::parse(text).unwrap();
            let expected: Vec<_> = queries
                .iter()
                .enumerate()
                .filter_map(|(i, q)| {
                    has_match_with_config(q, &mol, &MatchConfig::default()).then_some(i)
                })
                .collect();
            assert_eq!(set.matching_indices(&mol), expected, "{text}");
        }
    }
}

#[test]
fn outcomes_reports_found_not_found_and_budget_exhausted() {
    let mol = chematic_smiles::parse("c1ccccc1O").unwrap();
    let patterns = ["cO", "[#7]", "cccccc"];
    let set = SmartsSet::from_smarts(patterns).unwrap();
    assert_eq!(
        set.outcomes(&mol),
        [
            MatchOutcome::Found,
            MatchOutcome::NotFound,
            MatchOutcome::Found
        ]
    );

    let starved = set.with_config(MatchConfig {
        max_visit_budget: Some(0),
        ..Default::default()
    });
    // The `[#7]` screen proves its negative without a search.
    assert_eq!(
        starved.outcomes(&mol),
        [
            MatchOutcome::BudgetExhausted,
            MatchOutcome::NotFound,
            MatchOutcome::BudgetExhausted
        ]
    );
}

#[test]
fn outcomes_does_not_carry_exhaustion_to_the_next_pattern() {
    let mol = chematic_smiles::parse("c1ccccc1O").unwrap();
    // The first pattern runs out of budget; `[#8]` answers without a search.
    let set = SmartsSet::from_smarts(["cccccc", "[#8]"])
        .unwrap()
        .with_config(MatchConfig {
            max_visit_budget: Some(2),
            ..Default::default()
        });
    assert_eq!(
        set.outcomes(&mol),
        [MatchOutcome::BudgetExhausted, MatchOutcome::Found]
    );
}
