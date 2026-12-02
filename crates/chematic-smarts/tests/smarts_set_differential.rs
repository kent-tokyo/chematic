//! `SmartsSet` must return exactly what per-pattern `has_match_with_config`
//! returns. Patterns mix reaction-template style labels (`&H`, `&D`, `&+0`),
//! implicit and explicit bonds, rings, recursion, disjunctions and
//! negations; molecules are the first rows of the repository's 10k corpus.

use chematic_smarts::{MatchConfig, SmartsSet, has_match_with_config};

const PATTERNS: &[&str] = &[
    "[C&H2&D2&+0]-[O&H1&D1&+0]",
    "[c&H0&D3&+0]1:c:c:c:c:c:1",
    "C(=[O&D1&H0])-[O&D1&H1]",
    "[N&H1&D2&+0]-C(=O)",
    "[N&H2&D1&+0]-c",
    "Cl-[c&H0&D3&+0]",
    "[O&H0&D2&+0](-C)-c",
    "[#7]-C-C(-[#7])=[O&D1&H0]",
    "c1ccccc1",
    "c1ccncc1",
    "C1CCNCC1",
    "[R2]",
    "[r5]",
    "[x3]",
    "[$(C=O)]-[#8]",
    "[NX3;H2,H1;!$(NC=O)]",
    "[!#6;!#1]~[!#6;!#1]",
    "[Cl,Br,I]",
    "[#6]#[#7]",
    "[S](=O)(=O)-N",
    "*~*~*~*~*~*~*~*",
    "C=,#N",
    "[O;H1,-1]",
    "[N+](=O)[O-]",
    "[a;r6]-[A]",
    "C-C-C-C-C",
    "[C@H](N)C(=O)O",
    "F-C(-F)-F",
    "[#6;R]-[#6;!R]",
    "[c&H1&D2&+0]:[n&H0&D2&+0]",
    "O=C-N-C=O",
    "[CH3]",
    "[OH]c1ccccc1",
    "c-[N&H0&D3&+0](-C)-C",
];

fn corpus(n: usize) -> Vec<chematic_core::Molecule> {
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi"
    );
    std::fs::read_to_string(path)
        .expect("10k corpus")
        .lines()
        .filter_map(|l| l.split_whitespace().next())
        .filter_map(|s| chematic_smiles::parse(s).ok())
        .take(n)
        .collect()
}

#[test]
fn smarts_set_equals_per_pattern_matching() {
    let mols = corpus(400);
    assert!(mols.len() >= 300);
    for config in [
        MatchConfig::default(),
        MatchConfig {
            use_chirality: true,
            ..MatchConfig::default()
        },
    ] {
        let set = SmartsSet::from_smarts(PATTERNS)
            .unwrap()
            .with_config(config.clone());
        let mut matched = 0;
        for mol in &mols {
            let expected: Vec<usize> = (0..set.len())
                .filter(|&i| has_match_with_config(set.query(i).unwrap(), mol, &config))
                .collect();
            let candidates = set.candidates(mol);
            assert!(expected.iter().all(|i| candidates.contains(i)));
            assert_eq!(set.matching_indices(mol), expected);
            matched += expected.len();
        }
        assert!(matched > 500, "corpus exercises the patterns ({matched})");
    }
}

#[test]
fn smarts_set_accessors_errors_and_collect() {
    let err = SmartsSet::from_smarts(["C", "[C"]).unwrap_err();
    assert_eq!(err.index, 1);
    assert!(err.to_string().starts_with("SMARTS pattern 1: "), "{err}");
    let empty = SmartsSet::new(Vec::new());
    assert!(empty.is_empty());
    assert_eq!(empty.len(), 0);
    let config = MatchConfig {
        use_chirality: true,
        ..MatchConfig::default()
    };
    let queries = ["CO", "c1ccccc1"]
        .iter()
        .map(|s| chematic_smarts::parse_smarts(s).unwrap());
    let set: SmartsSet = queries.collect();
    assert!(!set.is_empty());
    assert!(format!("{set:?}").contains("PlanInfo"));
    let set = set.with_config(config.clone());
    assert!(set.config().use_chirality);
    let mol = chematic_smiles::parse("OCc1ccccc1").unwrap();
    assert_eq!(set.matching_indices(&mol), vec![0, 1]);
}

#[test]
fn anchored_query_set_keeps_query_positions() {
    let q = chematic_smarts::parse_smarts("[OH]C").unwrap();
    let set = chematic_smarts::AnchoredQuerySet::new(vec![None, Some(q.clone())]);
    assert_eq!(set.queries().len(), 2);
    assert!(set.queries()[0].is_none());
    assert_eq!(set.queries()[1].as_ref(), Some(&q));
}

#[test]
fn smarts_set_prefilter_handles_contradictions_and_odd_shapes() {
    // Conjunctions of two element sets, contradictory fixed fields, element-free
    // atoms, rings, query bonds with a leading non-class primitive, and
    // patterns with many labels: none may change the answer.
    let patterns = [
        "[C,N;N,O]",
        "[#6&#7]",
        "[C&c]",
        "[C;H1&H2]",
        "[!C&!N]",
        "[*;R]1~*~*~*~*~1",
        "C@;-C",
        "C!@;=C",
        "C1CC1",
        "[$(*=O)]",
        "[D4;C]",
        "[N;D1,D2;H2]",
        "[c;x2;r6]:[n;X2]",
        "C~[#7;!R]~*",
    ];
    let mols = corpus(150);
    let set = SmartsSet::from_smarts(patterns).unwrap();
    let config = MatchConfig::default();
    for mol in &mols {
        let expected: Vec<usize> = (0..set.len())
            .filter(|&i| has_match_with_config(set.query(i).unwrap(), mol, &config))
            .collect();
        assert_eq!(set.matching_indices(mol), expected);
    }
}
