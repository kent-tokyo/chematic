//! A chiral query atom with three written neighbours: the omitted fourth
//! ligand stands where the centre is written, with or without an H term.
use chematic_smarts::{
    MatchConfig, McsConfig, RdkitParityConfig, find_matches_rdkit_parity, find_matches_with_config,
    parse_smarts, query_to_smarts,
};
use chematic_smiles::parse;

fn config() -> MatchConfig {
    MatchConfig {
        use_chirality: true,
        ..Default::default()
    }
}

fn native(smarts: &str, smiles: &str) -> bool {
    let query = parse_smarts(smarts).unwrap();
    !find_matches_with_config(&query, &parse(smiles).unwrap(), &config()).is_empty()
}

fn rdkit_parity(smarts: &str, smiles: &str) -> bool {
    let config = RdkitParityConfig {
        base: config(),
        ..Default::default()
    };
    let query = parse_smarts(smarts).unwrap();
    let (matches, exhausted) =
        find_matches_rdkit_parity(&query, &parse(smiles).unwrap(), &config).unwrap();
    assert!(!exhausted);
    !matches.is_empty()
}

#[test]
fn omitted_hydrogen_stands_at_the_centre_however_it_is_spelled() {
    for smarts in [
        "[C@](C)(O)N",
        "[C@h](C)(O)N",
        "[C@,Si@H](C)(O)N",
        "[C@H](C)(O)N",
        "[C@H1](C)(O)N",
        "[C@!H0](C)(O)N",
        // After a preceding atom the first and last positions agree.
        "C[C@@](O)N",
        "C[C@@H](O)N",
    ] {
        assert!(native(smarts, "[C@H](C)(O)N"), "{smarts}");
        assert!(!native(smarts, "[C@@H](C)(O)N"), "{smarts}");
    }
}

#[test]
fn omitted_heavy_ligand_matches_like_the_fully_written_query() {
    for (short, full) in [
        ("[C@](C)(O)N", "[C@](F)(C)(O)N"),
        ("[C@](N)(C)O", "[C@](F)(N)(C)O"),
        ("[C@@](C)(N)O", "[C@@](F)(C)(N)O"),
        ("C[C@](O)N", "C[C@](F)(O)N"),
        ("O[C@@](C)N", "O[C@@](F)(C)N"),
    ] {
        for target in ["F[C@](C)(O)N", "F[C@@](C)(O)N"] {
            assert_eq!(
                native(short, target),
                native(full, target),
                "{short} {target}"
            );
        }
        assert_ne!(
            native(short, "F[C@](C)(O)N"),
            native(short, "F[C@@](C)(O)N"),
            "{short}"
        );
    }
}

#[test]
fn lone_pair_centres_follow_the_smiles_reader() {
    // SMILES reads the lone pair last, so the same text must match itself.
    for text in ["[S@](=O)(C)CC", "O=[S@](C)CC", "[S@@](C)(=O)CC"] {
        assert!(native(text, text), "{text}");
        let mirror = text.replace("@@", "!").replace('@', "@@").replace('!', "@");
        assert!(!native(text, &mirror), "{text}");
    }
}

#[test]
fn one_query_can_match_a_hydrogen_centre_and_a_lone_pair_centre() {
    // Raised in OpenSMILES issue #14. The matched atom, not the expression,
    // says whether a fourth ligand is missing. With the centre written first
    // the C and S matches are opposite arrangements in space, because the
    // SMILES reader places the lone pair last; after a preceding atom they
    // are the same arrangement.
    for (smarts, targets) in [
        (
            "[C,S;@](~O)(CC)C",
            [
                ("[C@H](O)(CC)C", "[C@@H](O)(CC)C"),
                ("[S@](=O)(CC)C", "[S@@](=O)(CC)C"),
            ],
        ),
        (
            "C[C,S;@](~O)CC",
            [
                ("C[C@H](O)CC", "C[C@@H](O)CC"),
                ("C[S@](=O)CC", "C[S@@](=O)CC"),
            ],
        ),
    ] {
        for (target, mirror) in targets {
            assert!(native(smarts, target), "{smarts} {target}");
            assert!(!native(smarts, mirror), "{smarts} {mirror}");
        }
    }
}

#[test]
fn rdkit_parity_matcher_keeps_rdkits_reading() {
    // RDKit 2026.09.3 GetSubstructMatches(query, useChirality=True).
    for (smarts, itself, mirror) in [
        ("[C@](C)(O)N", false, true),
        ("[C@h](C)(O)N", false, true),
        ("[C@,Si@H](C)(O)N", false, true),
        ("[C@H](C)(O)N", true, false),
        ("[C@H1](C)(O)N", true, false),
    ] {
        assert_eq!(rdkit_parity(smarts, "[C@H](C)(O)N"), itself, "{smarts}");
        assert_eq!(rdkit_parity(smarts, "[C@@H](C)(O)N"), mirror, "{smarts}");
    }
}

#[test]
fn written_queries_keep_the_orientation() {
    for smarts in ["[C@](C)(O)N", "C[C@](O)N", "[C@@](N)(C)O", "[C@H](C)(O)N"] {
        let query = parse_smarts(smarts).unwrap();
        let written = query_to_smarts(&query).unwrap();
        for target in ["[C@H](C)(O)N", "[C@@H](C)(O)N"] {
            assert_eq!(
                native(smarts, target),
                native(&written, target),
                "{smarts} {written}"
            );
        }
    }
}

#[test]
fn chiral_mcs_smarts_reads_the_same_natively_and_in_rdkit() {
    // The centre comes first in the inputs, and its fourth ligand differs.
    let first = parse("[C@](F)(Cl)(O)Br").unwrap();
    let second = parse("[C@](F)(Cl)(O)I").unwrap();
    let config = McsConfig {
        match_chiral_tag: true,
        ..Default::default()
    };
    let query = chematic_smarts::find_mcs_with_config(&[&first, &second], &config);
    assert_eq!(query.atoms.len(), 4);
    let text = chematic_smarts::mcs_query_to_smarts(&query).unwrap();
    for (target, expected) in [
        ("[C@](F)(Cl)(O)Br", true),
        ("[C@](F)(Cl)(O)I", true),
        ("[C@@](F)(Cl)(O)Br", false),
        ("[C@@](F)(Cl)(O)I", false),
    ] {
        let mol = parse(target).unwrap();
        let direct = find_matches_with_config(&query, &mol, &self::config());
        assert_eq!(!direct.is_empty(), expected, "{target}");
        assert_eq!(native(&text, target), expected, "{text} {target}");
        assert_eq!(rdkit_parity(&text, target), expected, "{text} {target}");
    }
}
