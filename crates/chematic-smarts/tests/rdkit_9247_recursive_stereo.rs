//! Recursive and top-level stereochemistry should follow the same matching rules.
use chematic_smarts::{
    match_vf2::{MatchConfig, has_match_with_config},
    parse_smarts,
};

#[test]
fn recursive_stereo_matches_the_equivalent_top_level_query() {
    let pattern = "OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O";
    let plain = parse_smarts(pattern).unwrap();
    let recursive = parse_smarts(&format!("[$({pattern})]")).unwrap();
    let examples = [
        ("OC[C@H]1O[C@H](O)[C@H](O)[C@@H](O)[C@@H]1O", true),
        ("OC[C@@H]1O[C@H](O)[C@H](O)[C@@H](O)[C@@H]1O", false),
    ];
    let config = MatchConfig {
        use_chirality: true,
        ..Default::default()
    };
    for (smiles, expected) in examples {
        let mol = chematic_smiles::parse(smiles).unwrap();
        assert_eq!(
            has_match_with_config(&plain, &mol, &config),
            expected,
            "{smiles}"
        );
        assert_eq!(
            has_match_with_config(&recursive, &mol, &config),
            expected,
            "{smiles}"
        );
    }
}
