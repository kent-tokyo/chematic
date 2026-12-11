use super::*;

fn mol(smiles: &str) -> Molecule {
    chematic_smiles::parse(smiles).unwrap()
}

fn explain(smiles: &str, smarts: &str) -> SubstructureExplanation {
    explain_smarts(smarts, &mol(smiles), &ExplainConfig::default()).unwrap()
}

#[test]
fn aliphatic_carbon_in_benzene() {
    let r = explain("c1ccccc1", "[C]");
    assert_eq!(r.status, ExplainStatus::Explained);
    println!("{}", r.summary());
    println!("{}", r.to_json());
    assert_eq!(r.causes.len(), 1);
    assert_eq!(r.causes[0].relaxed[0].kind, ConditionKind::Aromaticity);
    assert_eq!(r.causes[0].alternative_smarts.as_deref(), Some("[c]"));
}

#[test]
fn absent_element() {
    let r = explain("c1ccccc1", "NO");
    println!("{}", r.summary());
    assert_eq!(r.status, ExplainStatus::Explained);
}

#[test]
fn matched() {
    let r = explain("CCO", "[OH]");
    assert_eq!(r.status, ExplainStatus::Matched);
    assert_eq!(r.matches, vec![vec![2]]);
}

#[test]
fn bond_order_and_recursive() {
    let r = explain("CC=O", "CC-O");
    println!("{}", r.summary());
    assert_eq!(r.causes[0].relaxed[0].kind, ConditionKind::BondOrder);
    let r = explain("CCO", "[C;$(C=O)]");
    println!("{}", r.summary());
    assert!(r.causes[0].nested.is_some());
}

const FIXTURES: &str = include_str!("../../tests/data/explain_fixtures.tsv");

fn perceived_matches(query: &QueryMolecule, target: &Molecule, config: &MatchConfig) -> bool {
    !crate::find_match_atom_sets_perceived(query, target, config).is_empty()
}

/// Every printed relaxed / alternative SMARTS must re-parse and match the
/// target; the status must agree with the ordinary matcher.
#[test]
fn fixed_fixtures() {
    let mut failures = Vec::new();
    let mut count = 0;
    let mut causes = 0;
    let mut unwritten = 0;
    for line in FIXTURES.lines() {
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        count += 1;
        let cols: Vec<&str> = line.split('\t').collect();
        let (smiles, smarts, status, kinds, chir) = (cols[0], cols[1], cols[2], cols[3], cols[4]);
        let target = mol(smiles);
        let config = ExplainConfig {
            match_config: MatchConfig {
                use_chirality: chir == "1",
                ..Default::default()
            },
            ..Default::default()
        };
        let r = explain_smarts(smarts, &target, &config).unwrap();
        let query = parse_smarts(smarts).unwrap();
        let matched = perceived_matches(&query, &target, &config.match_config);
        if matched != (r.status == ExplainStatus::Matched) {
            failures.push(format!(
                "{smiles} {smarts}: matcher={matched} status={:?}",
                r.status
            ));
        }
        if r.status.as_str() != status {
            failures.push(format!(
                "{smiles} {smarts}: expected {status}, got {}\n{}",
                r.status.as_str(),
                r.summary()
            ));
            continue;
        }
        if kinds != "-" {
            let found = r.causes.iter().any(|c| {
                let mut ks: Vec<&str> = c.relaxed.iter().map(|x| x.kind.as_str()).collect();
                ks.sort_unstable();
                ks.dedup();
                ks.join(",") == kinds
            });
            if !found {
                failures.push(format!(
                    "{smiles} {smarts}: no cause of kinds {kinds}\n{}",
                    r.summary()
                ));
            }
        }
        for c in &r.causes {
            causes += 1;
            match &c.relaxed_smarts {
                Some(s) => {
                    let q = parse_smarts(s).unwrap();
                    if !perceived_matches(&q, &target, &config.match_config) {
                        failures.push(format!("{smiles} {smarts}: relaxed {s} does not match"));
                    }
                }
                None => unwritten += 1,
            }
            if let Some(s) = &c.alternative_smarts {
                let q = parse_smarts(s).unwrap();
                if !perceived_matches(&q, &target, &config.match_config) {
                    failures.push(format!("{smiles} {smarts}: alternative {s} does not match"));
                }
            }
        }
        // JSON is well formed.
        let json: serde_json::Value = serde_json::from_str(&r.to_json()).unwrap();
        assert_eq!(json["status"], r.status.as_str());
    }
    assert!(
        failures.is_empty(),
        "{} failures:\n{}",
        failures.len(),
        failures.join("\n---\n")
    );
    assert!(count >= 300, "only {count} fixtures");
    eprintln!("{count} fixtures, {causes} causes, {unwritten} relaxed queries without SMARTS");
}

#[test]
#[ignore]
fn show_samples() {
    for (s, q, c) in [
        ("F/C=C/F", "F/C=C\\F", true),
        ("F[C@](Cl)(Br)I", "F[C@@](Cl)(Br)I", true),
        ("CCO", "[OX1-]", false),
        ("c1ccncc1", "[$(n(C)C)]", false),
        ("CCOC", "[#6][CX3](=O)[#6]", false),
        ("COc1ccccc1", "[OX2H][cX3]:[c]", false),
    ] {
        let config = ExplainConfig {
            match_config: MatchConfig {
                use_chirality: c,
                ..Default::default()
            },
            ..Default::default()
        };
        let r = explain_smarts(q, &mol(s), &config).unwrap();
        println!("== {s} {q}\n{}", r.summary());
    }
}

#[test]
fn recursive_root_prefers_a_plausible_atom() {
    let r = explain("c1ccncc1", "[$(n(C)C)]");
    let cause = &r.causes[0];
    assert_eq!(cause.mapping, vec![3], "{}", r.summary());
    let nested = cause.nested.as_ref().unwrap();
    assert!(nested.atom_diagnostics.iter().all(|d| d.query_atom != 0));
}

#[test]
fn limits_are_reported() {
    let config = ExplainConfig {
        max_attempts: 2,
        ..Default::default()
    };
    let r = explain_smarts("[CX3](=O)[OX2H1]", &mol("CCOC(C)=O"), &config).unwrap();
    assert_eq!(r.status, ExplainStatus::LimitExceeded);
    assert_eq!(r.limit, Some(LimitReason::Attempts));
    assert!(r.summary().contains("attempt limit"));

    let config = ExplainConfig {
        attempt_visit_budget: 1,
        ..Default::default()
    };
    let r = explain_smarts("CCCCCC", &mol("C1CCCCC1CCCCC"), &config).unwrap();
    assert_eq!(r.status, ExplainStatus::LimitExceeded);
    assert_eq!(r.limit, Some(LimitReason::VisitBudget));
}

#[test]
fn empty_query_is_unsupported() {
    let r = explain_substructure(&QueryMolecule::new(), &mol("C"), &ExplainConfig::default());
    assert_eq!(r.status, ExplainStatus::Unsupported);
    let r = SubstructureExplanation::unsupported("rdkit parity mode", 1, 1);
    assert!(r.summary().contains("rdkit parity mode"));
}

#[test]
fn query_larger_than_target_says_so() {
    let r = explain("CC", "CCC");
    assert_eq!(r.status, ExplainStatus::Unexplained);
    assert!(
        r.summary()
            .contains("has 3 atoms but the target has only 2")
    );
}

#[test]
fn explanation_does_not_change_ordinary_matching() {
    for line in FIXTURES.lines().filter(|l| !l.starts_with('#')) {
        let cols: Vec<&str> = line.split('\t').collect();
        let target = mol(cols[0]);
        let query = parse_smarts(cols[1]).unwrap();
        let before =
            crate::find_match_atom_sets_perceived(&query, &target, &MatchConfig::default());
        let _ = explain_substructure_perceived(&query, &target, &ExplainConfig::default());
        let after = crate::find_match_atom_sets_perceived(&query, &target, &MatchConfig::default());
        assert_eq!(before, after, "{line}");
    }
}

#[test]
fn highlight_marks_failed_atoms_and_bonds() {
    let r = explain("CC=O", "CC-O");
    let h = r.highlight();
    assert_eq!(h.failed_bonds, vec![1]);
    assert_eq!(h.matched_atoms, vec![0, 1, 2]);
    let r = explain("c1ccccc1", "[C]");
    assert_eq!(r.highlight().failed_atoms, vec![0]);
}

#[test]
fn primitives_are_described_when_they_fail() {
    // Each query fails on its target through a different primitive; the
    // explanation must agree with the matcher and render as text and JSON.
    let cases = [
        ("CCO", "[Oh2]"),
        ("CCO", "[Cd3]"),
        ("CC(C)(C)C", "[Cd2]"),
        ("CCO", "[C^1]"),
        ("C=C", "[C^3]"),
        ("CCO", "[C^5]"),
        ("C1CCCCC1", "[C;!R]"),
        ("CC", "[CR]"),
        ("C[13CH3]", "[0*]C"),
        ("CC", "[13C]"),
        ("F[C@](Cl)(Br)I", "F[C@@](Cl)(Br)I"),
        ("FC(Cl)(Br)I", "F[C@](Cl)(Br)I"),
        ("C$C", "C=C"),
        ("C=C", "C$C"),
        ("C->[Fe]", "C-[Fe]"),
        ("CC", "C->C"),
        ("CC", "C~N"),
        ("CC", "[*]N"),
        ("[*]C", "[#0]N"),
        ("CC", "*-,=N"),
        ("CC", "C!-C"),
        ("CC", "[C;D1,D2;+1]"),
        ("CCN", "[N;z1]"),
        ("CCN", "[C;Z2]"),
        ("C1CC1", "[C;x3]"),
        ("C1CC1", "[C;R2]"),
        ("C1CC1", "[C;r5]"),
        ("C1CC1", "[C;k4]"),
        ("CCO", "[O;v3]"),
        ("CCO", "[O;X3]"),
        ("CCO", "[O;H2]"),
        ("CCO", "[O;D2]"),
        ("CCO", "[O;-1]"),
        ("CCO", "[O;a]"),
        ("c1ccccc1", "[c;A]"),
        ("C/C=C/C", "C/C=C\\C"),
        ("CC=O", "C[$(C-O)]"),
        ("CC(C)(C)C", "[C;d3]"),
        ("CCO", "[O;h2]"),
        ("CC", "[C;r5]"),
        ("CC", "[C;k5]"),
        ("CC", "[#6;R1]"),
        ("*CC", "[#7]C"),
        ("*CC", "[N]C"),
        ("C[13CH3]", "[12C]"),
        ("CC", "[#6;!13*]"),
        ("C=C", "[#6;^1]"),
        ("C#C", "[#6;^2]"),
        ("[Fe]", "[#26;^3]"),
        ("C1CC1", "[#6;x1]"),
        ("F[C@H](Cl)Br", "F[C@@H](Cl)Br"),
        ("FC=CF", "F/C=C/F"),
        ("C$C", "C-C"),
        ("C->[Fe]", "C=[Fe]"),
        ("CC", "C@C"),
        ("C1CC1", "C!@C"),
        ("CC", "C:C"),
        ("CC", "C=,#C"),
    ];
    for (smiles, smarts) in cases {
        for chirality in [false, true] {
            let target = mol(smiles);
            let config = ExplainConfig {
                match_config: MatchConfig {
                    use_chirality: chirality,
                    ..Default::default()
                },
                ..Default::default()
            };
            let Ok(r) = explain_smarts(smarts, &target, &config) else {
                continue;
            };
            let query = parse_smarts(smarts).unwrap();
            let matched = perceived_matches(&query, &target, &config.match_config);
            assert_eq!(
                matched,
                r.status == ExplainStatus::Matched,
                "{smiles} {smarts} {chirality}"
            );
            assert!(!r.summary().is_empty());
            let json: serde_json::Value = serde_json::from_str(&r.to_json()).unwrap();
            assert_eq!(json["status"], r.status.as_str());
            let _ = r.highlight();
            for cause in &r.causes {
                for c in &cause.relaxed {
                    assert!(!c.kind.as_str().is_empty());
                }
            }
        }
    }
    for status in [
        ExplainStatus::Matched,
        ExplainStatus::Explained,
        ExplainStatus::Unexplained,
        ExplainStatus::LimitExceeded,
        ExplainStatus::Unsupported,
    ] {
        assert!(!status.as_str().is_empty());
    }
    for reason in [LimitReason::Attempts, LimitReason::VisitBudget] {
        assert!(!reason.as_str().is_empty());
    }
}

#[test]
fn json_escapes_and_condition_names() {
    assert_eq!(
        super::report::json_str("a\"b\\c\nd\re\tf\u{1}"),
        "\"a\\\"b\\\\c\\nd\\re\\tf\\u0001\""
    );
    let kinds = [
        ConditionKind::Element,
        ConditionKind::Aromaticity,
        ConditionKind::BondOrder,
        ConditionKind::HydrogenCount,
        ConditionKind::Charge,
        ConditionKind::Stereo,
        ConditionKind::Ring,
        ConditionKind::Isotope,
        ConditionKind::Connectivity,
        ConditionKind::Valence,
        ConditionKind::Hybridization,
        ConditionKind::HeteroNeighbors,
        ConditionKind::Recursive,
        ConditionKind::Mixed,
    ];
    let names: std::collections::HashSet<&str> = kinds.iter().map(|k| k.as_str()).collect();
    assert_eq!(names.len(), kinds.len());
    // A term mixing kinds inside one OR is reported as mixed.
    let r = explain("CCO", "[N,$(C=O)]");
    assert_ne!(r.status, ExplainStatus::Matched);
    let r = explain("CC", "C-,@N");
    assert_ne!(r.status, ExplainStatus::Matched);
}

#[test]
fn zero_caps_and_attempts() {
    let config = ExplainConfig {
        max_reported_matches: 0,
        ..Default::default()
    };
    for (smiles, smarts) in [("CCO", "[OH]"), ("CC=O", "CC-O"), ("c1ccccc1", "[C]")] {
        let r = explain_smarts(smarts, &mol(smiles), &config).unwrap();
        assert!(!r.summary().is_empty());
    }
    let config = ExplainConfig {
        max_attempts: 0,
        ..Default::default()
    };
    let r = explain_smarts("[C]", &mol("c1ccccc1"), &config).unwrap();
    assert_eq!(r.status, ExplainStatus::LimitExceeded);
    assert_eq!(r.limit, Some(LimitReason::Attempts));
    for attempts in 1..4 {
        let config = ExplainConfig {
            max_attempts: attempts,
            ..Default::default()
        };
        let r = explain_smarts("[CX3](=O)[OX2H1]", &mol("CCOC(C)=O"), &config).unwrap();
        assert!(!r.summary().is_empty());
    }
}

#[test]
fn visit_budgets_stop_relaxation_searches() {
    let mut limits = std::collections::BTreeSet::new();
    for (smiles, smarts) in [
        ("CCOC(C)=O", "[CX3](=O)[OX2H1]"),
        ("c1ccccc1CCN", "[$(n(C)C)]"),
        ("CC(C)(C)CCCCCC", "C(C)(C)(C)C(C)(C)C"),
        ("C1CCCCC1CCO", "[C;R][C;R](O)N"),
    ] {
        for budget in [3, 10, 30, 100, 300] {
            let config = ExplainConfig {
                attempt_visit_budget: budget,
                ..Default::default()
            };
            let r = explain_smarts(smarts, &mol(smiles), &config).unwrap();
            assert!(!r.summary().is_empty());
            if let Some(l) = r.limit {
                limits.insert((l.as_str(), r.status.as_str()));
            }
        }
    }
    assert!(!limits.is_empty());
}

#[test]
fn inert_terms_and_whole_atom_relaxation() {
    // Chirality and isotope terms the matcher ignores cannot block a match.
    let ignore = ExplainConfig {
        match_config: MatchConfig {
            use_chirality: false,
            use_isotopes: false,
            ..Default::default()
        },
        ..Default::default()
    };
    for (smiles, smarts) in [("CC", "[C@H](F)Cl"), ("CC", "[13C]N")] {
        let r = explain_smarts(smarts, &mol(smiles), &ignore).unwrap();
        assert_ne!(r.status, ExplainStatus::Matched, "{}", r.summary());
        for cause in &r.causes {
            for c in &cause.relaxed {
                assert!(
                    !matches!(c.kind, ConditionKind::Stereo | ConditionKind::Isotope),
                    "{}",
                    r.summary()
                );
            }
        }
    }
    // One condition at a time cannot rescue an absent charged ring nitrogen;
    // all of its terms are then dropped together.
    let config = ExplainConfig {
        max_relaxed_conditions: 1,
        ..Default::default()
    };
    let r = explain_smarts("[N;H0;+1;R]C", &mol("CC"), &config).unwrap();
    assert_ne!(r.status, ExplainStatus::Matched, "{}", r.summary());
    // With almost no attempts the size-ordered search stops early.
    let config = ExplainConfig {
        max_attempts: 2,
        ..Default::default()
    };
    let r = explain_smarts("[N;H0;+1;R]C", &mol("CC"), &config).unwrap();
    assert_ne!(r.status, ExplainStatus::Matched, "{}", r.summary());
}

#[test]
fn non_tetrahedral_and_recursive_observations() {
    let chiral = ExplainConfig {
        match_config: MatchConfig {
            use_chirality: true,
            ..Default::default()
        },
        ..Default::default()
    };
    for (smiles, smarts) in [
        ("F[Pt@SP1](Cl)(Br)I", "F[Pt@](Cl)(Br)N"),
        ("C[C@H](O)CC(=O)N", "[C@@H]([$(C=O)])O"),
        ("CC(O)CC", "[C;$(C=O)]O"),
        ("[H][H]", "[^1]N"),
        ("*C", "[^1;#0]"),
        ("[Fe]", "[^4]"),
    ] {
        let r = explain_smarts(smarts, &mol(smiles), &chiral).unwrap();
        assert_ne!(r.status, ExplainStatus::Matched, "{}", r.summary());
        assert!(!r.summary().is_empty());
    }
}
