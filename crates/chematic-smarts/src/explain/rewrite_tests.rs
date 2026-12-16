use super::*;
use crate::explain::ExplainStatus;

fn mols(smiles: &[&str]) -> Vec<Molecule> {
    smiles
        .iter()
        .map(|s| chematic_smiles::parse(s).unwrap())
        .collect()
}

#[test]
fn hydroxyl_rewrite_loses_phenol_and_acid() {
    // ethanol, phenol, acetic acid, acetone
    let set = mols(&["CCO", "Oc1ccccc1", "CC(=O)O", "CC(C)=O"]);
    let r =
        compare_smarts_rewrite("[OX2H]", "[OX2H][CX4]", &set, &RewriteConfig::default()).unwrap();
    assert_eq!((r.molecules, r.both, r.neither), (4, 1, 1));
    assert!(r.gained.is_empty());
    assert_eq!(r.lost, vec![1, 2]);
    assert!(!r.same());
    // Acetic acid (4 heavy atoms) is smaller than phenol (7).
    let e = &r.lost_examples[0];
    assert_eq!((e.index, e.heavy_atoms), (2, 4));
    assert_eq!(e.old.status, ExplainStatus::Matched);
    assert_eq!(e.new.status, ExplainStatus::Explained);
    assert_eq!(e.new.query_smarts.as_deref(), Some("[OX2H][CX4]"));
    let summary = r.summary();
    assert!(summary.contains("No longer matched: 2"), "{summary}");
    assert!(summary.contains("molecule 2 (4 heavy atoms)"), "{summary}");
    let json = r.to_json();
    assert!(json.starts_with("{\"old_smarts\":\"[OX2H]\""), "{json}");
    assert!(json.contains("\"lost\":[1,2]"), "{json}");
    assert!(json.contains("\"gained_examples\":[]"), "{json}");
}

#[test]
fn reverse_rewrite_gains_and_more_examples_are_ordered() {
    let set = mols(&["Oc1ccccc1", "CCO", "CC(=O)O", "OCc1ccccc1"]);
    let config = RewriteConfig {
        max_examples: 2,
        ..RewriteConfig::default()
    };
    let r = compare_smarts_rewrite("[OX2H][CX4]", "[OX2H]", &set, &config).unwrap();
    assert_eq!(r.gained, vec![0, 2]);
    assert!(r.lost.is_empty());
    let picked: Vec<(usize, usize)> = r
        .gained_examples
        .iter()
        .map(|e| (e.index, e.heavy_atoms))
        .collect();
    assert_eq!(picked, vec![(2, 4), (0, 7)]);
    assert_eq!(r.gained_examples[0].old.status, ExplainStatus::Explained);
    assert!(r.summary().contains("Why the old query misses it"));
}

#[test]
fn identical_results_state_how_many_molecules_were_checked() {
    let set = mols(&["CCO", "CC"]);
    let r = compare_smarts_rewrite("[OH]", "[OX2H1]", &set, &RewriteConfig::default()).unwrap();
    assert!(r.same());
    assert!(r.summary().contains("Same result on all 2 molecules"));
    assert!(r.to_json().contains("\"same\":true"));
    let none = compare_smarts_rewrite("[OH]", "[OH]", &[], &RewriteConfig::default()).unwrap();
    assert_eq!(none.molecules, 0);
    assert!(none.summary().contains("on 0 molecules"));
}

#[test]
fn incremental_scan_reports_each_outcome_and_rejects_bad_smarts() {
    let mut scan = SmartsRewrite::new("[OX2H]", "[NX3]", RewriteConfig::default()).unwrap();
    let outcomes: Vec<&str> = mols(&["CCO", "CCN", "OCCN", "CC"])
        .iter()
        .enumerate()
        .map(|(i, m)| scan.add(i, m).as_str())
        .collect();
    assert_eq!(outcomes, ["lost", "gained", "both", "neither"]);
    let none = RewriteConfig {
        max_examples: 0,
        ..RewriteConfig::default()
    };
    let mut scan = SmartsRewrite::new("[OX2H]", "[NX3]", none).unwrap();
    scan.add(7, &mols(&["CCO"])[0]);
    let report = scan.clone().finish();
    assert_eq!(report.lost, vec![7]);
    assert!(scan.finish().lost_examples.is_empty());
    assert!(SmartsRewrite::new("[OX2H", "C", RewriteConfig::default()).is_err());
    assert!(SmartsRewrite::new("C", "C(", RewriteConfig::default()).is_err());
}

#[test]
fn chirality_option_reaches_the_matcher() {
    let set = mols(&["C[C@H](N)O", "C[C@@H](N)O"]);
    let config = RewriteConfig {
        explain: ExplainConfig {
            match_config: crate::MatchConfig {
                use_chirality: true,
                ..crate::MatchConfig::default()
            },
            ..ExplainConfig::default()
        },
        ..RewriteConfig::default()
    };
    let r = compare_smarts_rewrite("C[CH](N)O", "C[C@H](N)O", &set, &config).unwrap();
    assert_eq!(r.both + r.lost.len(), 2);
    assert_eq!(r.lost.len(), 1, "{}", r.summary());
}
